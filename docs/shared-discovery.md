# Shared three-tool discovery through CheckV

Version 0.8.0 uses geNomad, viralVerify and VirSorter2 as three peer callers.
It merges their passing sets, applies nonviral exclusions, then runs CheckV
and the established host-only filter. Each caller retains its scoring,
classification and sample-mode thresholds; all three use the common gene set.
Changing the predictor can change predictions relative to independent old-tool
runs. This is an algorithmic input change and needs matched biological
benchmarking in addition to software regression checks.

```mermaid
flowchart TD
    A[Contig FASTA files] --> B[Length filter and input validation]
    B --> C[One Pyrodigal-gv gene prediction]
    C --> D[Shared proteins, coordinates, RBS and contig mapping]
    D --> G[geNomad annotation with MMseqs]
    G --> GN[geNomad classification and calibration]
    D --> H[One shared VS/VV HMM search]
    H --> HV[Restore viralVerify model IDs and hits]
    H --> HS[Restore VirSorter2 model IDs and features]
    HV --> VV[viralVerify frequency classifier]
    HS --> VS[VirSorter2 RF, boundaries and rescoring]
    GN --> U[Union of three passing sets]
    VV --> U
    VS --> U
    U --> X[Nonviral exclusions]
    X --> Q[CheckV with common genes for selected contigs]
    Q --> F[Remove host-only candidates lacking viral genes]
    F --> O[Per-sample checked viral contigs]
```

## Run

The main pipeline now uses this route without an opt-in flag:

```bash
ViOTUcluster -i contigs/ -r reads/ -o job/ -d /path/to/db \
  --non-con -n 32 -P 2 -T 2
```

For discovery alone, without read mapping or vOTU construction:

```bash
ViOTUcluster_Discover --input contigs/ --output job/ --database /path/to/db \
  --mode non-concentration --threads 32 --max-cpu-jobs 2
```

The default standalone groups match the main pipeline's `Mix` setting:
`dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae`. Set `--groups` explicitly to restrict
the groups. The main pipeline derives groups from its existing sample-type
option. `--min-length` defaults to 2500 bp.

The optional `--config cpu.json` selects database paths; the main pipeline
accepts the same file as `--discovery-config cpu.json`. No model configuration
is needed. Paths in the JSON resolve relative to that file. Supported path keys:

| Key | Default under `--database` |
|---|---|
| `virsorter_db` | `db/` with `hmm/`, `group/`, `rbs/` |
| `genomad_db` | `genomad_db/` |
| `checkv_db` | `checkv-db-v1.5/` |
| `viralverify_hmm` | `ViralVerify/nbc_hmms.h3m` |
| `viralverify_table` | Resolved from an existing viralVerify runtime |
| `shared_hmm_dir` | `viotucluster_shared_hmm/` |

If the frequency table is outside the active/managed viralVerify environment,
set `viralverify_table` explicitly; see `examples/discovery_cpu.json`. Software
installation and biological database download remain separate operations.
`ViOTUcluster_Discover --check --database /path/to/db --config cpu.json`
checks runtime/database availability without running the searches.

## CPU stages and parallelism

`all` is the default. The same workflow can be stopped at ordinary CPU stage
boundaries and resumed later:

```bash
ViOTUcluster_Discover --stage prepare --input contigs/ --output job/ --threads 32
ViOTUcluster_Discover --stage cpu --output job/ --database /path/to/db \
  --config cpu.json --mode non-concentration --threads 32 --max-cpu-jobs 2
ViOTUcluster_Discover --stage merge --output job/ --database /path/to/db \
  --config cpu.json --threads 32 --max-cpu-jobs 2
```

`prepare` filters sequences and predicts genes. `cpu` runs all three callers.
`merge` validates the exact completed caller files, applies exclusions and runs
CheckV. The merge mode must match the caller mode. `all` can start CheckV for
one sample while callers for other samples still run.

The scheduler bounds the sum of allocated CPU threads by `--threads` and the
number of concurrent tasks by `--max-cpu-jobs` (default 2). The main command
uses `-P` for discovery and `-T` for downstream concurrency; both default to 2.
A single ready task may use all available threads. Failed tasks stop dependent
work and cancel sibling commands. Main-stage timeouts recycle owned process
trees. Task allocations and start/end times are recorded in JSON.

Ready tasks receive whole CPU threads jointly, respecting each task's cap.
The default geNomad/HMM pair has equal startup shares: 12 threads start 6+6,
24 start 12+12, and a one-thread budget runs the branches serially. No
sample-specific HMM/geNomad weight is required.

After admitting ready tasks, the scheduler offers otherwise idle CPUs to
running HMM model queues. For a single 24-thread sample, geNomad finishing
releases its 12 threads and the HMM queue grows from 12 to 24 without
restarting or reloading the target proteins. Additional ready samples take
priority over growing an existing queue. The sum of task allocations remains
within the requested total, including when several HMM queues are active.

Running HMM allocations only grow; active models never have CPUs forcibly
reclaimed. Fixed native commands keep their startup thread allocation.
The queue uses one public PyHMMER `Pipeline` per worker, clears it after each
model, preserves the full ORF multiset, and emits model results in original
query order. Failure or cancellation wakes waiting workers and closes the
queue. The internal `SharedHMM/<sample>/cpu_budget.json` controls admission;
users continue setting only the normal total-thread and task-count options.

`Discovery/tasks.json` records task `cpu_allocations`. Shared HMM
`search.json` records `worker_pool.initial_threads`, `peak_active_queries`
and the observed allocation history. A reused completed search does not
execute the pool again.

VirSorter2 region processing uses a bounded process pool over contig chunks.
Each process caches parsed inputs and models; its RF predictions use one
thread. Region rescoring submits batches of up to 512 feature vectors instead
of creating a tree-thread pool for every region. Chunk outputs are merged in
the original contig order before the existing group/boundary merge kernels.
The same route runs serially for small inputs or a one-thread budget.

## Shared work and reuse

* Pyrodigal-gv 0.3.2 / Pyrodigal 3.6.3 predicts genes once per exact DNA sequence
  and predictor settings. Gene coordinates use the original contig frame;
  tool-specific ID/RBS views reuse those coordinates and proteins.
* The five VirSorter2 HMM sources and viralVerify HMM source share one search.
  Identical model contents are deduplicated and original IDs are restored.
  The complete ORF target multiset is preserved, including identical proteins,
  so per-tool target counts and E-value context are preserved.
* geNomad's MMseqs annotation remains separate. CheckV's HMM/DIAMOND searches
  also remain separate because they use different databases and semantics.
  CheckV contamination uses PyHMMER to load the selected candidate proteins
  once and share the complete target multiset across query threads. Its
  `E=10`, seed, HMMER table precision, model score cutoffs, annotation and
  region algorithms are retained. HMM files use filename order so that the
  native first-wins rule for equal rounded scores is repeatable. The old
  filesystem-dependent order can choose a different equal-score model.
  Search details are recorded in `checkv/tmp/hmmsearch_pyhmmer.json`.
* Valid native tool outputs are reused when genes, DNA, database, relevant
  settings, implementation and actual output files still match. Completed
  shared HMM searches are reused on the same basis.
* Preparation binds each input FASTA and all public gene files directly in
  `Discovery/prepared.json`. No model exchange package is created or required.

For both sample modes, take the union of the three passing sets first.
Then remove geNomad plasmid calls. Non-concentration mode additionally excludes
viralVerify `Plasmid`, `Chromosome` and `Uncertain - plasmid or chromosomal`
calls, retaining the existing mode policy. Both modes now include VirSorter2
positives in the union; the 0.7.4 non-concentration final union omitted them.
CheckV postfilter removes a candidate when `viral_genes == 0` and either
`host_genes > 0` or `provirus == Yes`.

## Outputs

| Path | Content |
|---|---|
| `FilteredSeqs/` | Length-filtered original contigs |
| `SharedGenes/<sample>/` | Shared FASTA, proteins, GFF, gene and contig tables |
| `SharedHMM/<sample>/` | Common HMM hits and source-specific restored views |
| `Discovery/<sample>/` | Three caller outputs, pre-CheckV candidates and CheckV results |
| `SeprateFile/<sample>/<sample>_viral_evidence.tsv` | Per-contig caller and exclusion decisions |
| `SeprateFile/<sample>/<sample>_filtered.fasta` | Final checked viral contigs |
| `Discovery/{prepared,cpu,run,tasks}.json` | Input identity, completion and task trace |

`SeprateFile` retains its historical spelling for compatibility. Continue with
[the downstream workflow](downstream.md) after `all` or `merge` completes.
