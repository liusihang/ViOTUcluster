# Shared discovery through CheckV

`ViOTUcluster_Discover` runs geNomad, viralVerify, VirSorter2 and ESMCapsid-S as
four peer evidence producers. It merges their passing sets, applies the selected
sample mode's nonviral exclusions, runs CheckV and applies the existing quality
post-filter. It stops before binning, quantification and ESMCapsid-C.

This discovery route uses a bounded Python executor. It does not execute or
import Snakemake, generate a Snakefile, or replace installed package methods.
VirSorter2's feature, group RF, provirus-boundary, trimmed-region rescoring and
finalization kernels are callable modules under `_vendor/virsorter/`, with source
hashes and GPL attribution. geNomad and CheckV remain independent scientific
libraries with explicit shared-protein entry points in `native_inputs.py`.

## Execution and the CPU/GPU fork

```mermaid
flowchart TD
    input["Input FASTA samples"] --> prepare["prepare: length filter, metadata and shared Pyrodigal-gv"]
    prepare --> public["Shared FAA, GFF, gene coordinates and contig mapping"]
    public --> gn["CPU: geNomad annotation, classifiers, proviruses, calibration and summary"]
    public --> hmm["CPU: joint VS/VV HMM search on each sample's complete ORF multiset"]
    library["Content-deduplicated VS five-bank + VV library"] --> hmm
    hmm --> vv["CPU: VV native frequency classifier"]
    hmm --> vs["CPU: VS group features, RF, boundaries and trimmed-region rescoring"]
    public --> proteinpackage["Portable ScreenInput: proteins + mapping + contig metadata"]
    proteinpackage --> transfer["Optional copy to a separate GPU host"]
    transfer --> s["screen: persistent S model, exact-AA reuse, length/token batches"]
    s --> evidence["Per-sample protein scores and contig hallmarks"]
    evidence --> resultpackage["Optional evidence-only return package"]
    resultpackage --> verify["Verify sample, DNA/protein/mapping identities, coordinates and score coverage"]
    gn --> union["Four-way union for each ready sample"]
    vv --> union
    vs --> union
    verify --> union
    union --> exclude["Mode-specific nonviral exclusions"]
    exclude --> subset["Original candidate contigs and shared protein subset"]
    subset --> cv["CheckV HMM, DIAMOND, contamination and completeness"]
    cv --> final["Post-filter, evidence tables and final FASTA"]
    evidence --> final
```

In `all`, S and CPU work run concurrently. geNomad starts without waiting for the
joint HMM result. Samples can advance independently: a sample's CheckV task can
start once its three CPU callers and its checked S evidence are ready, even while
S is processing another sample. The complete run succeeds only after all tasks,
including S, have completed.

`--threads` is the aggregate CPU budget for the active tasks, including the S
feeder in `all`. Internal BLAS, RF and TensorFlow threads are bounded as well.
`--max-cpu-jobs` limits concurrent CPU tasks (default 2); choose it according to
available RAM and the size of the databases. CPU child processes cannot reserve
the S GPU. Task start/end times, allocations and status are in
`Discovery/tasks.json`. A failed branch stops sibling subprocess groups and
prevents successful run completion.

## Run everything on one host

```bash
ViOTUcluster_Discover --stage all \
  --input contigs/ --output job/ --database /path/to/database \
  --hallmark-config both.json --threads 32 --max-cpu-jobs 2
```

The default stage is `all`, so the previous standalone command remains usable.
`both.json` contains the S model configuration and any CPU database overrides.
Its `python` field may point to a separate S Python environment on the same host.
The main pipeline's `--hallmark-config` and `--capsid-config` routes use this
stage; only the latter enables the separately configured downstream C stage.

## Run CPU and GPU work on different hosts

1. Prepare the common proteins on the CPU host. No database or S model is needed.

   ```bash
   ViOTUcluster_Discover --stage prepare \
     --input contigs/ --output job/ --threads 32
   ```

   `job/ScreenInput/` contains `screen-input.json` and, for each sample, only
   `proteins.faa`, `genes.tsv` and `contigs.tsv`. It contains no DNA or HMM/RF
   database. Paths inside the package are relative. To publish a second copy,
   add `--export-screen /export/protein_input` to `prepare`.

2. Start the three CPU callers. An S configuration is not required.

   ```bash
   ViOTUcluster_Discover --stage cpu \
     --output job/ --database /path/to/database \
     --config cpu.json --threads 32 --max-cpu-jobs 2
   ```

3. Copy the complete `ScreenInput/` directory to the GPU host. Run S there while
   the CPU branch continues. The GPU environment needs neither the CPU callers
   nor their databases.

   ```bash
   ViOTUcluster_Discover --stage screen \
     --screen-input /work/protein_input \
     --output /work/s_job --hallmark-config s.json --threads 4 \
     --export-results /export/s_evidence
   ```

   `--export-results` copies only scores, hallmarks and completion receipts.
   The resumable SQLite score cache, logs and model assets stay on the GPU host.
   Repeating the command with the same `/work/s_job` resumes from cached scores.
   Changing only S thresholds reinterprets the two saved head scores.

4. Copy `/export/s_evidence/` back to the CPU host, then merge and run CheckV.

   ```bash
   ViOTUcluster_Discover --stage merge \
     --output job/ --screen-results /work/returned_s_evidence \
     --database /path/to/database --config cpu.json \
     --threads 32 --max-cpu-jobs 2
   ```

   `merge` uses the CPU branch's recorded sample mode. If `--mode` is supplied,
   it must match. It checks CPU output hashes, the complete sample set and S
   input/model identities before quality analysis. A missing or partial S run
   is an error; it cannot become a negative S call. Changed protein files,
   shifted coordinates, missing/duplicate protein rows, inconsistent contig
   counts and mixed S identities are rejected.

The portable input binds each sample's source DNA digest, complete FAA, gene
mapping and contig metadata. The model identity includes content fingerprints
of the S assets, screening implementation, preprocessing, thresholds and relevant
runtime settings. Moving a package does not change its identity.

## Configuration and environments

Use `environments/viotucluster-discovery-cpu.yml` for the new CPU route and
`environments/viotucluster-discovery-gpu.yml` for isolated S execution, then install
ViOTUcluster itself in the applicable environment. These discovery environments
have no Snakemake dependency. Older full-pipeline environment files retain their
legacy tools for routes outside this standalone discovery implementation.

Minimal CPU configuration:

```json
{
  "viralverify_table": "/path/to/classifier_table_uniq.txt"
}
```

Minimal S configuration:

```json
{
  "s_model": "/path/to/ESMCapsid-S",
  "device": "cuda",
  "batch_size": 4,
  "screen_max_tokens": 1022
}
```

Optionally set `python` to the S Python executable and `screen_token_budget` to a
positive padded-token budget. The batcher sorts by processed length, respects
both `batch_size` and the token budget, and restores original output row order.
The model, preprocessing limits and positive decision thresholds remain those
of the frozen S release.

Optional CPU paths are `virsorter_db`, `genomad_db`, `checkv_db`,
`viralverify_hmm`, `viralverify_table` and `shared_hmm_dir`. Relative paths resolve
against the JSON configuration file. Default database subdirectories are `db/`,
`genomad_db/`, `checkv-db-v1.5/`, `ViralVerify/nbc_hmms.h3m` and
`viotucluster_shared_hmm/`. The deployed em root is `/media/em/student/db/Virus`
(capital V). The frequency table is required, but the viralVerify executable is
not required for this route. Supply its actual path in `cpu.json`.

## Shared calculations and retained semantics

Public genes use Pyrodigal-gv `meta=True, mask=True`. Prediction is bounded and
parallel over distinct DNA sequences, with per-thread finders and an ordered
SQLite cache writer. Duplicate DNA reuses prediction; all sample, contig and ORF
identities remain explicit. Samples with no length-qualified contigs produce
empty evidence and final FASTA without running the CPU classifiers.

The coordinate policy preserves original contigs and their partial end genes.
Exact terminal-repeat evidence is recorded once. Private circular extensions
and group-specific gene recalling are disabled in the shared route. Full
origin-spanning ORFs are not reconstructed by this policy.

The VS/VV HMM library deduplicates only identical model content, retaining
calibration, cutoffs and source aliases. Search uses the full ORF target multiset
of each sample; neither protein deduplication nor cross-sample target merging is
applied to HMM inference. `E=1e-10,T=30` follows PyHMMER's existing semantics:
`T` overrides reporting `E`, with the native inclusion defaults. Raw sequence and
domain scores, flags, coordinates, Z and domZ remain available. VS source order
and best-hit tie handling are preserved; VV retains repeated and unknown HMM
tokens for its existing frequency classifier.

VS shares parsed GFF data, an indexed HMM table and a per-worker RF cache across
full-sequence classification, boundary search and trimmed-region rescoring.
Its original feature rounding, selected columns and region algorithm remain in
place. geNomad retains its marker/sequence classifiers and sample-specific
calibration. A final cutoff change can reuse its completed annotation and
classification stages. CheckV consumes the validated candidate protein subset;
its own HMM and DIAMOND analyses remain independent of the VS/VV search.

S separately deduplicates exact cleaned AA sequences, scores them once and
restores every ORF occurrence. Content-identified score namespaces prevent model
or preprocessing changes from consuming incompatible cached scores. CheckV
fields are retained; S capsid counts are recorded separately in the post-filter
evidence.

## Outputs and verification

- `Discovery/prepared.json`: source/sample and common-input completion.
- `ScreenInput/`: portable protein-only fork.
- `SharedGenes/`, `SharedHMM/`: common genes, metadata and raw HMM evidence.
- `Discovery/<sample>/`: CPU caller results, raw `candidates.fasta` and CheckV.
- `Discovery/cpu.json`: complete CPU branch and output hashes.
- `Hallmark/`: S run information and persistent score cache on the GPU host.
- `ScreenResults/<sample>.json`, `screen-results.json`: checked S completion.
- `SeprateFile/<sample>/<sample>_filtered.fasta`: final selected contigs.
- `<sample>_viral_evidence.tsv`: four-way union and exclusion decisions.
- `<sample>_filtered_checkv_evidence.tsv`: CheckV post-filter with separate S counts.
- `Discovery/run.json`: combined/merge completion or failure.

Performance comparisons must use the same host, inputs, databases and resources.
Distinguish cold execution from annotation/model/file-cache reuse. Reference
controls validate software semantics; they do not establish discovery accuracy
or a general acceleration factor for real metagenomes.
