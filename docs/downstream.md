# Continue after CheckV: vOTUs and CPU profiling

`ViOTUcluster_Downstream` continues a completed three-tool discovery `all` or
`merge` directory. The main pipeline uses the same implementation by default.

| Stage | Work | Needs |
|---|---|---|
| `catalog` | Optional vRhyme binning, dRep/BLAST ANI clustering, final shared genes | Paired reads when binning is enabled |
| `cpu` | Parallel final quality, taxonomy, alignment, strict CheckM coverage and TPM | CPU tools, databases and paired reads |
| `merge` | Validate exact catalog coverage and assemble final metadata | Completed catalog/CPU files |
| `all` | Run the three stages in order | Same CPU runtime |

```mermaid
flowchart TD
    A[Completed discovery through CheckV] --> B[Optional vRhyme binning]
    B --> C[dRep for bins and BLAST ANI for unbinned contigs]
    C --> G[Final vOTUs, genes and source membership]
    G --> Q[Quality: reuse matching CheckV context or recompute]
    G --> T[Taxonomy: reuse matching geNomad annotation or recompute]
    G --> R[Per-sample final-reference alignment]
    R --> V[Strict CheckM coverage]
    V --> P[Mapped-reads per length TPM]
    Q --> M[Validate and write final vOTU metadata]
    T --> M
    P --> M
```

## Run

```bash
ViOTUcluster_Downstream --output job/ --database /path/to/db --raw-reads reads/ \
  --config cpu.json --threads 32 --max-cpu-jobs 2
```

`--config` is optional. To use only unbinned contigs, add `--disable-binning`.
The existing beta `--reassemble` option is retained; its real assembly path
has not been newly validated for this candidate.

Stages can also run separately:

```bash
ViOTUcluster_Downstream --stage catalog --output job/ --raw-reads reads/ \
  --threads 32 --max-cpu-jobs 2
ViOTUcluster_Downstream --stage cpu --output job/ --raw-reads reads/ \
  --database /path/to/db --threads 32 --max-cpu-jobs 2
ViOTUcluster_Downstream --stage merge --output job/
```

`merge` needs no reads, discovery databases or models. `catalog` leaves an
`awaiting_cpu` state; `cpu` leaves `awaiting_merge`. `all` produces the final
metadata directly and never waits for another inference workflow.

## Scientific rules and reusable work

Unbinned clustering retains 95% ANI, 85% target coverage and 0% query coverage.
Bin dRep retains the existing parameters. Final IDs are unique `vOTU1`, `vOTU2`,
etc. `vOTU_members.tsv` records every cluster member, source sample, source ID,
representative status and DNA digest, including all bins in a dRep cluster.
Existing bin concatenation is retained.

Verified upstream gene bundles seed the final DNA prediction cache. Matching
DNA, predictor versions, meta/mask settings and coordinate policy reuse the
predictions. Changed sequences use Pyrodigal-gv. Public gene files are checked
against the prepared-input receipt before reuse.

geNomad taxonomy is inherited for unchanged DNA with identical genes, matching
annotation settings, database and implementation. Confirmed absence of a
lineage marker is reusable and retains the established unclassified value.
Changed sequences are annotated using their final shared proteins. Positional
lineage ranks retain empty slots and handle geNomad's `Viruses` root correctly.

CheckV quality is inherited only for an identical complete candidate DNA and
protein target multiset with matching database/runtime. Changed search context
is recomputed using final shared proteins. Final quality estimation does not
repeat the upstream candidate exclusion or postfilter.

Reads are mapped to the final cross-sample catalog. Binning BAMs cannot replace
these alignments. Mapping and coverage have separate checkpoints: a CheckM
filter change can reuse a valid BAM. Coverage retains proper-pair behavior and
`-a 0.98 -e 0.02 -m 20`, followed by the existing mapped-reads/length TPM.
Optional CPU JSON keys are `checkm_min_align`, `checkm_max_edit_dist` and
`checkm_min_qc`. Each sample must have exactly one `<sample>_R1*.fastq[.gz]`
and one `<sample>_R2*.fastq[.gz]` (also `.fq[.gz]`).

Independent quality, taxonomy and mapping tasks share `--threads` and
`--max-cpu-jobs`. BWA/view/sort threads share the mapping task's allocation;
one- and two-CPU allocations use sequential intermediate alignment files.
Failures cancel dependent/sibling work and cannot publish completed metadata.

## Outputs and environment

| Path | Content |
|---|---|
| `Summary/vOTU/vOTU.fasta` | Final unique vOTU sequences |
| `Summary/vOTU/vOTU_members.tsv` | Full membership and provenance |
| `Summary/vOTU/vOTU.Abundance.csv` | One row per vOTU, sample columns |
| `Summary/vOTU/vOTU.Taxonomy.csv` | Existing tab-delimited taxonomy format |
| `Summary/vOTU/vOTU_CheckRes/quality_summary.tsv` | Final quality |
| `Summary/vOTU/vOTU_Metadata.tsv` | Joined contig, quality and taxonomy metadata |
| `Downstream/{catalog,cpu,run,tasks}.json` | Completion and reuse evidence |

The source YAML installer includes the dependencies for both discovery and
downstream. Stage-only environment files are also available under
`environments/`; binning retains the managed `environments/vrhyme.yml` runtime.
Reuse a complete CheckM database with `CHECKM_DATA_DIR` or the installer's
`--checkm-data-dir`; database setup is separate from software installation.
