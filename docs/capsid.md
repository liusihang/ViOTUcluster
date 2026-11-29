# ESMCapsid integration

For the shared discovery route, use the [staged downstream pipeline](downstream.md)
to reuse public genes/S scores and run C on a separate GPU host. The standalone
protein/vOTU commands below remain available for independent inputs.

ESMCapsid-S supplies an additional **capsid hallmark evidence source during
viral contig discovery**. The shared discovery route predicts ORFs once with
Pyrodigal-gv and supplies those proteins to all four callers. S screens every
length-filtered input contig, including those not identified by geNomad,
VirSorter2 or viralVerify. The four passing sets are merged, then nonviral
exclusions and CheckV filtering are applied.

After vOTU construction, the current **ESM2-650M + 82,600 unique capsid-sequence
MLM + structure LoRA C model** can characterize the resulting capsids. The S
model, two screening heads, preprocessing and thresholds are unchanged.

```text
Length-filtered contigs → shared Pyrodigal-gv ORFs
    ├── geNomad annotation + sequence classification ─────────┐
    ├── shared HMM search → VirSorter2 features + classifier ─┤
    │                    └→ viralVerify frequency classifier ┤
    └── deduplicated protein sequences → ESMCapsid-S ─────────┤
                                                            ↓
                      Four-way union → nonviral exclusions → CheckV
                                                            ↓
                                  Binning → vOTUs → optional C characterization
```

## Installation and local assets

Use Python 3.10 or 3.11 for the capsid runtime. The original pipeline can remain
in its own environment. Install the reviewed S inference toolkit and ViOTUcluster:

```bash
python -m pip install '.[capsid,discovery]'
```

Copy `examples/capsid_config.json`, set actual local paths, and remove
`annotation_heads` or the `assembly_heads`/`head_plan` pair if those optional
outputs are not requested. All model loading is offline. Set `python` to the
capsid environment's Python when the main pipeline uses a different environment.
The installed ViOTUcluster capsid module is launched with that Python.

For upstream discovery alone, use `examples/hallmark_config.json`. This needs
only S model assets, alongside the native callers and shared discovery
dependencies; no C model, LoRA or property heads are required. See
[shared discovery through CheckV](shared-discovery.md) for the pinned native
interfaces, database paths and common coordinate policy.

## Upstream capsid hallmarks

```bash
# Run the four callers and CheckV, stopping before downstream analysis.
ViOTUcluster_Discover -i contigs/ -o results/ -d database/ \
  --hallmark-config hallmark.json --mode non-concentration --threads 8

# Add S evidence to viral discovery, without downstream C characterization.
ViOTUcluster -i contigs/ -r reads/ -o results/ -d database/ --non-con \
  --hallmark-config hallmark.json

ViOTUcluster_AllinOne -r reads/ -o results/ -d database/ -a megahit --non-con \
  --hallmark-config hallmark.json

# Run the S hallmark detector independently on all supplied contigs.
ViOTUcluster_Hallmark --config hallmark.json --input contigs/ --output results/
ViOTUcluster_Hallmark --config hallmark.json --check
```

The main pipeline uses the same shared discovery stage when either capsid
configuration option is provided. S and the native CPU callers can run
concurrently; all four must finish before candidate selection. A
high-confidence S capsid ORF provides an additional route into the candidate
contig set. Existing viral candidates are retained even if S finds no capsid.
The mode-specific plasmid/chromosome exclusion rules apply to the combined set.

S evidence is also passed to the post-CheckV filter: a positive capsid counts as
an externally detected viral gene, so an otherwise rescued contig is not removed
solely because CheckV's HMM annotations report `viral_genes=0`. The original
CheckV fields are not overwritten. An adjacent table records external capsid
counts and filter decisions.

Per sample, the detector writes
`SeprateFile/<sample>/RoughViralPrediction/esmcapsid/protein_scores.tsv` and
`contig_hallmarks.tsv`. Cross-validation writes `<sample>_viral_evidence.tsv`,
including `baseline_selected`, `esmcapsid_hallmark`, `selected` and the decision
reason. `added_capsid_hallmark` marks a contig not selected by the original rule.
These are candidate-discovery decisions, not experimental confirmation of a virus.

Candidate selection is recomputed from the current four evidence tables instead
of reusing an old `_filtered.fasta`. S failure or a missing evidence table stops
the workflow. The shared gene, HMM and S score caches are reused only for
matching inputs, model assets and relevant settings. With neither capsid
option, the original three-tool execution route remains available; its passing
sets also use a union before the mode-specific exclusions.

`s_model` must contain the existing S model, tokenizer, custom code, and
`heads/two_stage_layer16_hardneg/` with the unchanged two classifiers and their
normalization files. The published S layer index, pooling and thresholds are
preserved by reusing the pinned S inference toolkit.

`c_model` points to the current ESM2 MLM model, not the older 1152-dimensional
ESMC release. `c_adapter` points to its existing LoRA directory. The loader
restores all LoRA tensors and verifies their values. C uses complete sequences,
excludes special tokens, and captures **raw block 33** for annotation embeddings
and **raw block 28** for the three assembly heads. Raw block 33 precedes the
ESM2 final layer normalization; it is not interchangeable with the final
`hidden_states[-1]` representation.

`assembly_heads` is the `heads/esm2_joint` directory from the three-task run,
including `sasa`, `diameter` and `tnumber`, each with seeds 17, 43 and 97.
`head_plan` is that run's existing `Plan.json`. Inference restores each saved
normalization, target scale and network, then averages the three seed predictions.
No weights are fitted or thresholds tuned in this pipeline.

`annotation_heads` contains portable `.npz` coefficient exports from the saved
ESM2 block-33 logistic probes. Use `scripts/export_capsid_annotation_heads.py`
in the original RAPIDS environment to export them once. They use residue-only
mean pooling followed by L2 normalization; fold probabilities are averaged.
The old ESMC property heads must not be used with the ESM2 encoder.

## Preflight and commands

Check paths without loading the models or requiring a GPU:

```bash
ViOTUcluster_Capsid --config capsid.json --check
```

Run discovery with S and downstream C characterization together:

```bash
ViOTUcluster_AllinOne -r reads/ -o results/ -d database/ -a megahit --con \
  --capsid-config capsid.json

ViOTUcluster -i contigs/ -r reads/ -o results/ -d database/ --con \
  --capsid-config capsid.json
```

Add capsid analysis to an existing result without rerunning upstream tools:

```bash
ViOTUcluster_Capsid --config capsid.json --viotu-output results/
```

The default input is `results/Summary/vOTU/vOTU.fasta`. The stage calls Prodigal
and keeps its gene coordinates and completeness flags. It also accepts an
independent vOTU FASTA, or an existing protein FASTA without nucleotide coordinates:

```bash
ViOTUcluster_Capsid --config capsid.json --votu-fasta votu.fasta --output capsid_run/
ViOTUcluster_Capsid --config capsid.json --proteins proteins.faa --output protein_run/
```

Output directories must be new. Use `--output` to choose a new directory when
rerunning only the capsid stage. Missing assets or failed inference return a
nonzero exit code; the main workflow also reports failure if this stage fails.

## Outputs

The full workflow writes `Summary/Capsid/` and `Log/Capsid.log`:

| File | Contents |
| --- | --- |
| `proteins.faa`, `genes.gff` | Predicted ORFs and coordinates, for nucleotide inputs |
| `capsid_predictions.tsv` | Every protein, S scores/decision, processed length, ORF/vOTU mapping and embedding row |
| `capsid_candidates.faa` | Selected proteins with unique internal IDs |
| `c_embeddings.npy` | Raw block-33 residue mean, 1280 columns |
| `c_assembly_embeddings.npy` | Raw block-28 residue mean, 1280 columns |
| `c_embedding_ids.tsv` | Explicit ID-to-row mapping shared by both arrays |
| `capsid_properties.tsv` | Per-candidate short axis, T label/score and optional taxonomy/fold predictions |
| `capsid_sasa.tsv.gz` | Assembly-state SASA in Å², one-based residue position and amino acid |
| `votu_capsid_summary.tsv` | One row per vOTU with ORF/capsid counts and linked protein IDs |
| `votu_capsid_abundance.csv` | One row per vOTU, joining its existing abundance without duplicating it per protein |
| `run.json` | Completion/failure, model paths, representations, counts and elapsed time |

Proteins rejected by S remain in the screening table. A vOTU with no selected
capsid remains in the vOTU summary. An empty candidate set produces valid
zero-row arrays with 1280 columns. Unrequested property outputs are left blank;
they are not filled with numerical zeros. S retains its released token-length
limit and reports truncation; C does not silently truncate. Large proteins may
require a smaller batch size or a larger GPU.

Classification and assembly values are model predictions. T-number classes and
assembly-model domain follow the existing training artifacts; this software
integration does not add biological validation or alter their benchmark scope.
