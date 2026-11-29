"""Continue checked discoveries into the existing binning and vOTU algorithms."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from .discovery import _prepared
from .discovery_executor import Commands, Task, execute
from .shared_genes import prepare_genes, predictor_namespace
from .shared_io import SequenceCache, file_digest, link_input, write_json
from .screen_exchange import identity
from .downstream_state import table, write_table, checkpoint, cpu_env, binary_stamp


def discovery_sources(root):
    root = Path(root)
    prepared = _prepared(root)
    completed = json.loads((root / "Discovery/run.json").read_text())
    if completed.get("status") != "completed" or completed.get("dataset_id") != prepared["dataset_id"]:
        raise ValueError("Complete the four-way merge and CheckV before starting downstream")
    counts = {row["sample"]: row for row in completed["samples"]}
    if set(counts) != {row["sample"] for row in prepared["samples"]}:
        raise ValueError("Discovery completion omits a prepared sample")
    sources = []
    for sample in prepared["samples"]:
        name = sample["sample"]
        path = root / "SeprateFile" / name / (name + "_filtered.fasta")
        original = {record.id: str(record.seq).upper() for record in SeqIO.parse(root / sample["fasta"], "fasta")}
        records = list(SeqIO.parse(path, "fasta"))
        if len(records) != counts[name]["retained_after_checkv"] or len({record.id for record in records}) != len(records):
            raise ValueError("Post-CheckV sequence counts changed: " + name)
        if any(original.get(record.id) != str(record.seq).upper() for record in records):
            raise ValueError("Post-CheckV sequences differ from their shared gene reference: " + name)
        if counts[name].get("final_sha256") and file_digest(path) != counts[name]["final_sha256"]:
            raise ValueError("Post-CheckV FASTA changed after completion: " + name)
        sources.append({"sample": name, "path": path, "sha256": file_digest(path), "count": len(records)})
    return prepared, sources


def find_reads(raw, sample):
    raw = Path(raw)
    result = []
    for mate in ("R1", "R2"):
        candidates = sorted(path.resolve() for path in raw.rglob(sample + "_" + mate + "*")
                            if path.is_file() and any(path.name.lower().endswith(ext) for ext in
                            (".fastq", ".fq", ".fastq.gz", ".fq.gz")))
        if len(candidates) != 1:
            raise ValueError("Expected exactly one {} FASTQ for {}: {}".format(mate, sample, len(candidates)))
        result.append(candidates[0])
    return result


def _module(name):
    source = Path(__file__).resolve().parent.parent / "Modules" / name
    if source.is_file():
        return source
    from .pipeline import ViOTUclusterPipeline
    # Use the same installed/source script resolution as the existing CLI.
    return Path(ViOTUclusterPipeline._find_script_dir(None)) / name


def _vrhyme_runtime(prefix=None):
    """Skip stale prepacked shebangs and use a runnable managed environment."""
    prefix = Path(prefix or sys.prefix)
    active = shutil.which("vRhyme")
    candidates = ([Path(active)] if active else []) + [prefix / "envs/vRhyme/bin/vRhyme", prefix.parent / "vRhyme/bin/vRhyme"]
    for path in candidates:
        if not path.is_file() or not os.access(path, os.X_OK):
            continue
        with path.open("rb") as handle:
            first = handle.readline(512)
        if first.startswith(b"#!"):
            words = first[2:].decode(errors="replace").split()
            if not words or not Path(words[0]).is_file():
                continue
            if Path(words[0]).name == "env" and (len(words) < 2 or not shutil.which(words[1], path=str(path.parent) + os.pathsep + os.environ.get("PATH", ""))):
                continue
        return path
    raise ValueError("No runnable vRhyme command in the active or managed vRhyme environments")


def _bin_sample(root, sample, raw, reassemble, threads, commands, save_intermediate=False):
    name = sample["sample"]
    work = root / "Downstream/Binning" / name
    staged = work / "SeprateFile" / name / (name + "_filtered.fasta")
    link_input(sample["path"], staged)
    work.joinpath("Log").mkdir(exist_ok=True)
    reads = find_reads(raw, name)
    module = _module("binning_merge_module.sh")
    vrhyme = _vrhyme_runtime()
    signature = {"fasta": sample["sha256"], "reads": [[str(path), path.stat().st_size, path.stat().st_mtime_ns] for path in reads],
                 "reassemble": reassemble, "module": file_digest(module),
                 "save_intermediate": save_intermediate,
                 "tools": {key: binary_stamp(key) for key in ("bwa", "sambamba")}, "vrhyme": binary_stamp(str(vrhyme))}
    unbinned = work / "Summary/SeperateRes/unbined" / (name + "_unbined.fasta")
    def action():
        # The staging tree is owned by this one sample checkpoint. Removing it
        # never touches discovery or a previous production output directory.
        for relative in ("Summary", "SeprateFile/" + name + "/Binning"):
            path = work / relative
            if path.exists():
                shutil.rmtree(path)
        env = cpu_env(1)
        env["PATH"] = str(vrhyme.parent) + os.pathsep + env.get("PATH", "")
        env.update(OUTPUT_DIR=str(work), RAW_SEQ_DIR=str(Path(raw).resolve()), FILES=str(work / (name + ".fasta")),
                   VIOTUCLUSTER_SINGLE_FILE=str(work / (name + ".fasta")),
                   SAMBAMBA_SAVE_INTERMEDIATE=str(save_intermediate).lower(),
                   THREADS=str(threads), THREADS_PER_FILE=str(threads), REASSEMBLE=str(reassemble).lower(),
                   VIOTUCLUSTER_PYTHON=sys.executable, ScriptDir=str(module.parent),
                   ALIGN_THREADS=str(max(1, threads - 2)), VIEW_THREADS="1", SORT_THREADS="1",
                   VIOTUCLUSTER_SERIAL_ALIGNMENT=str(threads < 3).lower())
        commands.run(["bash", str(module)], work / "binning.log", env)
        bins = sorted((work / "Summary/SeperateRes/bins").glob("*.fasta"))
        return {"bins": [str(path.relative_to(work)) for path in bins],
                "binning_skipped": "insufficient_eligible_contigs" if (work / "SeprateFile" / name / "Binning/insufficient_eligible_contigs.txt").is_file() else None,
                "bin_outputs": {str(path.relative_to(work)): file_digest(path) for path in bins}}
    marker = work / "binning.json"
    previous = json.loads(marker.read_text()) if marker.is_file() else {}
    # Bind bin files as well as unbinned output on replay.
    for relative, digest in previous.get("detail", {}).get("bin_outputs", {}).items():
        if not (work / relative).is_file() or file_digest(work / relative) != digest:
            signature["stale_bin_output"] = relative
    result = checkpoint(work, "binning", signature, action, [unbinned])
    return {"unbinned": unbinned, "bins": [work / relative for relative in result["detail"]["bins"]]}


def _cluster_unbinned(root, records, provenance, threads, commands):
    folder = root / "Downstream/Clustering"
    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / "unbinned.fasta"
    with fasta.open("w") as handle:
        SeqIO.write(records, handle, "fasta")
    clusters = folder / "clusters.tsv"
    signature = {"fasta": file_digest(fasta), "ani": 95, "tcov": 85, "qcov": 0,
                 "tools": {key: binary_stamp(key) for key in ("blastn", "makeblastdb")},
                 "algorithms": {key: file_digest(Path(__file__).with_name(key + ".py")) for key in ("anicalc", "aniclust")}}
    def action():
        if len(records) < 2:
            clusters.write_text("".join(record.id + "\t" + record.id + "\n" for record in records))
            return {"sequences": len(records), "blast_searches": 0}
        prefix, hits, ani = folder / "blast_db", folder / "blast.tsv", folder / "ani.tsv"
        env = cpu_env(threads)
        commands.run(["makeblastdb", "-in", str(fasta), "-dbtype", "nucl", "-out", str(prefix)], folder / "makeblastdb.log", env)
        commands.run(["blastn", "-query", str(fasta), "-db", str(prefix), "-outfmt", "6 std qlen slen", "-max_target_seqs", "10000",
                      "-out", str(hits), "-num_threads", str(threads)], folder / "blast.log", env)
        commands.run([sys.executable, "-m", "ViOTUcluster.anicalc", "-i", str(hits), "-o", str(ani)], folder / "ani.log", env)
        commands.run([sys.executable, "-m", "ViOTUcluster.aniclust", "--fna", str(fasta), "--ani", str(ani), "--out", str(clusters),
                      "--min_ani", "95", "--min_tcov", "85", "--min_qcov", "0"], folder / "cluster.log", env)
        return {"sequences": len(records), "blast_searches": 1}
    checkpoint(folder, "cluster", signature, action, [clusters])
    by_id = {record.id: record for record in records}
    members = {}
    for line in clusters.read_text().splitlines():
        representative, group = line.split("\t")
        if representative not in by_id:
            raise ValueError("Unknown vOTU representative in ANI clustering")
        members[representative] = group.split(",")
    assigned = [name for group in members.values() for name in group]
    if len(assigned) != len(set(assigned)) or set(assigned) != set(by_id):
        raise ValueError("ANI clustering does not partition the current contigs")
    # The original SelectCluster writes selected records in input FASTA order.
    return [(record, [provenance[name] for name in members[record.id]]) for record in records if record.id in members]


def _cluster_bins(root, bins, provenance, min_length, threads, commands):
    if not bins:
        return []
    folder = root / "Downstream/BinClustering"
    folder.mkdir(parents=True, exist_ok=True)
    inputs = folder / "inputs"
    inputs.mkdir(exist_ok=True)
    names = []
    for index, source in enumerate(bins, 1):
        path = inputs / ("bin{:09d}.fasta".format(index))
        link_input(source, path)
        names.append(path)
    selected = folder / "selected.tsv"
    signature = {"inputs": [file_digest(path) for path in names], "min_length": min_length,
                 "tools": {name: binary_stamp(name) for name in ("dRep", "fastANI", "mash")},
                 "implementation": file_digest(__file__)}
    def action():
        run = folder / "run"
        if run.exists():
            shutil.rmtree(run)
        commands.run(["dRep", "dereplicate", str(run), "-g"] + [str(path) for path in names] +
                     ["--ignoreGenomeQuality", "--skip_plots", "-pa", "0.8", "-sa", "0.95", "-nc", "0.85", "-comW", "0", "-conW", "0",
                      "-strW", "0", "-N50W", "0", "-sizeW", "1", "-centW", "0", "-l", str(min_length), "-p", str(threads)],
                     folder / "drep.log", cpu_env(threads))
        survivors = sorted((run / "dereplicated_genomes").glob("*.fasta"))
        with (run / "data_tables/Cdb.csv").open() as handle:
            clusters = {row["genome"]: row["secondary_cluster"] for row in csv.DictReader(handle)}
        rows = []
        for path in survivors:
            group = clusters[path.name]
            members = [path.name] + sorted(name for name, cluster in clusters.items() if cluster == group and name != path.name)
            rows.append({"file": path.name, "members": ",".join(members)})
        write_table(selected, rows, ["file", "members"])
        return {"bins": len(names), "selected_bins": len(survivors)}
    checkpoint(folder, "drep", signature, action, [selected])
    results = []
    # Keep the existing per-bin concatenation convention; IDs are unique here.
    for row in table(selected):
        index = int(Path(row["file"]).stem[3:]) - 1
        source = bins[index]
        sequence = "".join(str(record.seq) for record in SeqIO.parse(source, "fasta"))
        members = [provenance[int(Path(name).stem[3:]) - 1] for name in row["members"].split(",")]
        results.append((SeqRecord(Seq(sequence), id=source.stem, description=""), members))
    return results


def build_catalog(root, raw=None, disable_binning=False, reassemble=False, threads=8, max_cpu_jobs=2, min_length=None, save_intermediate=False):
    root = Path(root).resolve()
    prepared, sources = discovery_sources(root)
    min_length = prepared["min_length"] if min_length is None else min_length
    if min_length < 0:
        raise ValueError("Minimum vOTU length cannot be negative")
    folder = root / "Downstream"
    folder.mkdir(exist_ok=True)
    final = root / "Summary/vOTU/vOTU.fasta"
    final.parent.mkdir(parents=True, exist_ok=True)
    mapping = root / "Summary/vOTU/vOTU_members.tsv"
    commands = Commands()
    staged = {}
    tasks = []
    if not disable_binning:
        if raw is None:
            raise ValueError("Binning requires --raw-reads")
        tasks = [Task(sample["sample"], lambda cpus, sample=sample: _bin_sample(root, sample, raw, reassemble, cpus, commands, save_intermediate), cpus=threads)
                 for sample in sources if sample["count"]]
        staged, records = execute(tasks, threads, max_cpu_jobs, commands)
        write_json(folder / "binning-tasks.json", {"tasks": records})
    unbinned, provenance, bins, bin_provenance = [], {}, [], []
    index = 0
    for sample in sources:
        name = sample["sample"]
        path = staged[name]["unbinned"] if name in staged else sample["path"]
        for record in SeqIO.parse(path, "fasta"):
            if len(record.seq) < min_length:
                continue
            index += 1
            internal = "source{:09d}".format(index)
            provenance[internal] = {"source_sample": name, "source_contig": record.id, "source_kind": "contig",
                                    "source_sha256": hashlib.sha256(str(record.seq).upper().encode()).hexdigest()}
            unbinned.append(SeqRecord(record.seq, id=internal, description=""))
        if name in staged:
            for path in staged[name]["bins"]:
                bins.append(path)
                bin_provenance.append({"source_sample": name, "source_contig": path.stem, "source_kind": "bin",
                    "source_sha256": hashlib.sha256("".join(str(r.seq).upper() for r in SeqIO.parse(path, "fasta")).encode()).hexdigest()})
    signature = {"dataset_id": prepared["dataset_id"], "sources": [(s["sample"], s["sha256"]) for s in sources],
                 "binning": not disable_binning, "reassemble": reassemble, "min_length": min_length,
                 "bins": [file_digest(path) for path in bins], "implementation": file_digest(__file__)}
    def action():
        cluster_tasks = [Task("unbinned", lambda cpus: _cluster_unbinned(root, unbinned, provenance, cpus, commands), cpus=threads)]
        if bins:
            cluster_tasks.append(Task("bins", lambda cpus: _cluster_bins(root, bins, bin_provenance, min_length, cpus, commands), cpus=threads))
        clustered, records = execute(cluster_tasks, threads, min(max_cpu_jobs, len(cluster_tasks)), commands)
        write_json(folder / "clustering-tasks.json", {"tasks": records})
        selected = clustered["unbinned"] + clustered.get("bins", [])
        sequences, rows = [], []
        for index, (record, members) in enumerate(selected, 1):
            votu = "vOTU{}".format(index)
            sequences.append(SeqRecord(record.seq, id=votu, description=""))
            for member_index, member in enumerate(members):
                rows.append(dict(member, votu_id=votu, representative=int(member_index == 0)))
        temporary = final.with_suffix(".tmp")
        with temporary.open("w") as handle:
            SeqIO.write(sequences, handle, "fasta")
        os.replace(temporary, final)
        write_table(mapping, rows, ["votu_id", "source_sample", "source_contig", "source_kind", "source_sha256", "representative"])
        return {"votu_count": len(sequences), "members": len(rows)}
    result = checkpoint(folder, "catalog-build", signature, action, [final, mapping])
    from .downstream_genes import seed_shared_predictions
    with SequenceCache(root / "SharedGenes/sequence_cache.sqlite", predictor_namespace()) as cache:
        seeded = seed_shared_predictions(root, prepared, cache)
        genes = prepare_genes(final, folder / "Genes", cache, threads, allow_empty=True)
    catalog_id = identity({"fasta": file_digest(final), "genes": {name: file_digest(folder / "Genes" / name) for name in ("proteins.faa", "genes.tsv", "contigs.tsv")},
                           "mapping": file_digest(mapping)})
    value = {"status": "completed", "schema": "viotucluster-catalog-v1", "catalog_id": catalog_id,
             "dataset_id": prepared["dataset_id"], "samples": [s["sample"] for s in sources], "min_length": min_length,
             "disable_binning": disable_binning, "reassemble": reassemble, "build": result,
             "genes": genes, "seeded_upstream_dna": seeded, "files": {str(path.relative_to(root)): file_digest(path) for path in
                                        [final, mapping] + [folder / "Genes" / name for name in ("proteins.faa", "genes.tsv", "genes.gff", "contigs.tsv")]}}
    write_json(folder / "catalog.json", value)
    return value


def load_catalog(root):
    root = Path(root).resolve()
    value = json.loads((root / "Downstream/catalog.json").read_text())
    if value.get("schema") != "viotucluster-catalog-v1" or value.get("status") != "completed":
        raise ValueError("Complete --stage catalog first")
    for relative, digest in value["files"].items():
        if file_digest(root / relative) != digest:
            raise ValueError("Final vOTU catalog or shared gene input changed: " + relative)
    return value
