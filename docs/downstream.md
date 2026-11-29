# Continue after CheckV: vOTUs, profiling and ESMCapsid-C

`ViOTUcluster_Downstream` continues a completed discovery `all` or `merge`
directory without repeating the four callers. The main `ViOTUcluster` shared
route uses this same implementation when a hallmark/capsid configuration is supplied.

| Stage | Work | Runtime |
|---|---|---|
| `catalog` | Optional existing vRhyme binning; existing dRep/BLAST ANI clustering; final shared genes and portable C input | CPU; paired reads if binning is enabled |
| `cpu` | Final quality, taxonomy and per-sample strict CheckM TPM | CPU databases and paired reads; no S/C |
| `capsid` | Reuse S, fill missing S evidence if needed, ESM2 MLM + LoRA C and frozen heads | Model environment; proteins only |
| `merge` | Check CPU/C products and join final tables | CPU; no models or discovery databases |
| `all` | Catalog, concurrent CPU/C branches and merge | CPU and configured model Python |

```mermaid
flowchart TD
    A[Completed four-way discovery and CheckV] --> B[Optional existing vRhyme binning]
    B --> C[Existing dRep / BLAST ANI vOTU construction]
    C --> G[Final shared genes and source mapping]
    G --> Q[CPU: final quality]
    G --> T[CPU: final taxonomy]
    C --> R[CPU: per-sample final-reference alignment and CheckM TPM]
    G --> P[Portable proteins, coordinates and prior S evidence]
    P --> S[GPU: fill missing S evidence if needed]
    S --> E[GPU: exact-sequence C cache and frozen heads]
    E --> X[Checked C result package]
    Q --> F[Final vOTU metadata and linked capsid tables]
    T --> F
    R --> F
    X --> F
```

CPU jobs and one GPU worker share the `--threads` budget in `all`.
`--max-cpu-jobs` bounds simultaneous CPU tasks (default 2). BWA/view/sort
streaming threads share their task allocation; one- or two-CPU tasks use
sequential intermediate alignment files. Coverage need not wait for taxonomy.
CPU and GPU jobs on separate hosts use independent host budgets.

## Separate CPU and GPU execution

On the CPU host, after upstream `merge`:

```bash
ViOTUcluster_Downstream --stage catalog --output job/ \
  --raw-reads reads/ --threads 32 --max-cpu-jobs 2

# Transfer job/CapsidInput/ while CPU work continues.
ViOTUcluster_Downstream --stage cpu --output job/ \
  --raw-reads reads/ --database /path/to/db --config cpu.json \
  --threads 32 --max-cpu-jobs 2
```

Add `--disable-binning` to `catalog` for the existing unbinned-only route.
Unbinned clustering retains 95% ANI, 85% target coverage and 0% query coverage;
bin dRep retains its current parameters. All final IDs become unique `vOTU1`,
`vOTU2`, etc. `vOTU_members.tsv` preserves source samples, IDs, representative
status and sequence digests. Existing bin concatenation and optional legacy
beta reassembly behavior are retained.

On the GPU host:

```bash
ViOTUcluster_Downstream --stage capsid \
  --capsid-input /work/CapsidInput --capsid-config c.json \
  --output /work/c_run --export-results /export/c_results
```

The equivalent direct entry is:

```bash
ViOTUcluster_Capsid --capsid-input /work/CapsidInput --config c.json \
  --output /work/c_run --export-results /export/c_results
```

Use `examples/capsid_characterization.json` for C only. S assets are unnecessary
when every final protein has prior S scores. For changed/reassembled sequences
with unscored proteins, include the S fields from `examples/capsid_config.json`.
Only missing exact sequences are screened when the S identity matches. A changed
S model/runtime or relevant setting starts a separate namespace and recomputes
S instead of mixing evidence. The frozen S heads and thresholds are unchanged.

Return the exported evidence to the CPU host:

```bash
ViOTUcluster_Downstream --stage merge --output job/ \
  --capsid-results /work/returned_c_results
```

`merge` needs no reads, discovery databases or model environment. Missing C is
an error; use `--without-capsid` explicitly to finalize CPU results alone.
Wrong catalogs, changed files, missing/duplicate proteins, shifted coordinates,
incorrect embedding rows and incomplete residue coverage are rejected before
installing results.

Same-host execution:

```bash
ViOTUcluster_Downstream --stage all --output job/ --raw-reads reads/ \
  --database /path/to/db --config cpu.json --capsid-config capsid.json \
  --threads 32 --max-cpu-jobs 2
```

The C configuration's `python` selects the model environment. Both environments
need this development package, or its absolute source parent on `PYTHONPATH`
with `python -m ViOTUcluster.downstream`.

## Reuse rules

* A verified upstream gene bundle can seed the DNA cache even when an earlier
  run did not retain its cache. Predictor versions, meta/mask settings,
  coordinate policy and checked protein/gene files must match. Unchanged DNA
  needs no new gene prediction; changed DNA uses Pyrodigal-gv.
* S is reused by exact cleaned protein sequence and source model identity.
  Final coordinates come from the final gene bundle, including changed DNA.
* C runs once per unique full protein sequence. Its namespace binds the MLM,
  LoRA, heads, implementation and runtime. Per-protein pooled block 33/28
  vectors, physical/annotation predictions and residue SASA survive failure.
  Long C sequences are never truncated. Results map back to every ORF/vOTU.
* geNomad taxonomy is inherited for unchanged DNA with identical actual genes,
  matching annotation settings, database and scientific implementation.
  Changed sequences are annotated using final shared proteins.
* CheckV quality is inherited only for an identical complete candidate DNA and
  protein target multiset with matching database/runtime, remapping IDs. A
  changed search context is recomputed from shared proteins. The final quality
  summary does not repeat discovery exclusion or post-CheckV selection.
* Reads are aligned against the final cross-sample catalog; sample binning BAMs
  cannot substitute for it. Alignment and coverage have separate checkpoints.
  Changed CheckM filters reuse the BAM; changed reads/reference rebuild it.

Coverage retains CheckM proper-pair behavior and `-a 0.98 -e 0.02 -m 20`,
followed by the existing mapped-reads/length TPM. Optional CPU JSON keys are
`checkm_min_align`, `checkm_max_edit_dist`, `checkm_min_qc`. Each sample must have
exactly one supported R1 and R2 FASTQ.

Taxonomy keeps the eight named output columns. The formatter removes geNomad's
literal `Viruses` root and preserves empty positional ranks, so realm/family
labels are not shifted. Missing marker assignments retain `Unclassified_virus`.

## Outputs and installation

`CapsidInput/` contains `capsid-input.json`, `proteins.faa`, `genes.tsv`,
`contigs.tsv`, `prior_scores.tsv`. It includes no DNA, weights or CPU databases.
C exports contain predictions, candidate proteins, pooled arrays, embedding
IDs, properties, full residue SASA and a per-vOTU summary with checked receipts;
the inference cache stays on the GPU host.

| File | Meaning |
|---|---|
| `Summary/vOTU/vOTU.fasta` | Final representative DNA and unique vOTU IDs |
| `Summary/vOTU/vOTU_members.tsv` | vOTU-to-source membership and provenance |
| `Summary/vOTU/vOTU.Abundance.csv` | One row per vOTU; sample columns |
| `Summary/vOTU/vOTU.Taxonomy.csv` | Existing tab-delimited taxonomy format |
| `Summary/vOTU/vOTU_CheckRes/quality_summary.tsv` | Final quality; reuse provenance in `Downstream/Quality/` |
| `Summary/vOTU/vOTU_Metadata.tsv` | Quality, taxonomy and optional capsid counts |
| `Summary/Capsid/capsid_predictions.tsv` | Every final ORF, S scores and final coordinates |
| `Summary/Capsid/capsid_properties.tsv` | Per-capsid architecture/classification and physical predictions |
| `Summary/Capsid/c_embedding_ids.tsv` | Protein/vOTU to pooled-array row mapping |
| `Summary/Capsid/capsid_sasa.tsv.gz` | Full-sequence assembly-state residue SASA |
| `Summary/Capsid/capsid_sources.tsv` | Capsid to representative source provenance |
| `Summary/Capsid/votu_capsid_abundance.csv` | Capsid counts joined to vOTU abundance once |

Multiple capsids do not multiply a vOTU's abundance. Distinct capsid physical
properties are retained per protein without imposing an average on a vOTU.
`Downstream/{catalog,cpu,run,tasks}.json` and step receipts record completion
and reuse. `awaiting_cpu_and_capsid` / `awaiting_merge` are idle handoff states.

Use `environments/viotucluster-downstream-cpu.yml` and
`environments/viotucluster-discovery-gpu.yml`; optional binning retains the
separate `environments/vrhyme.yml` runtime. These shared routes do not require
an installed VirSorter workflow or Snakemake. Legacy environments remain for
legacy entry points.

When reusing a complete CheckM database during Conda installation, export
`CHECKM_DATA_DIR=/absolute/existing/checkm_data` before creating the CPU
environment. The Bioconda CheckM post-link script otherwise downloads another
genome-tree database. Coverage still uses the existing strict CheckM method.
