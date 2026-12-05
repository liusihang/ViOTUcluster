"""One HMM search for VirSorter2 and the project's PyHMMER viralVerify.

Queries are deduplicated; the target ORF multiset is deliberately unchanged.
Source names, order and categories are restored before either tool filters hits.
"""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import time

from .shared_io import file_digest, write_json as _json_write


SEARCH_OPTIONS = {"E": 1e-10, "T": 30.0, "incE": 0.01, "incdomE": 0.01, "seed": 42}
VS_DATABASES = (
    ("vir", "hmm/viral/combined.h3m"),
    ("arc", "hmm/pfam/Pfam-A-Archaea.h3m"),
    ("bac", "hmm/pfam/Pfam-A-Bacteria.h3m"),
    ("euk", "hmm/pfam/Pfam-A-Eukaryota.h3m"),
    ("mixed", "hmm/pfam/Pfam-A-Mixed.h3m"),
)
HIT_FIELDS = ["model_id", "protein_id", "score", "evalue", "pvalue", "bias",
              "reported", "included", "Z", "domZ", "domains"]
ALIAS_FIELDS = ["model_id", "tool", "category", "source_index", "model_index", "name", "accession"]


def model_digest(hmm):
    """Hash lossless binary model parameters, excluding identifier metadata.

    Binary HMM serialization includes emissions, transitions, composition,
    calibration and cutoffs. Unlike pickle, it does not retain source offsets.
    Annotation fields are retained (conservatively declining extra deduplication).
    """
    model = hmm.copy()
    model.name = b"shared-model"
    for field in ("accession", "description", "command_line", "creation_time"):
        setattr(model, field, None)
    output = io.BytesIO()
    model.write(output, binary=True)
    return hashlib.sha256(output.getvalue()).hexdigest()


def database_sources(virsorter_db, viralverify_hmm):
    return [{"tool": "virsorter2", "category": category,
             "path": str(Path(virsorter_db) / relative)} for category, relative in VS_DATABASES] + [
        {"tool": "viralverify", "category": "nbc", "path": str(viralverify_hmm)}]


def prepare_library(sources, output):
    import fcntl
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    # Multiple sample batches may share this prepared database directory.
    with (output / ".build.lock").open("w") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        return _prepare_library_locked(sources, output)


def _prepare_library_locked(sources, output):
    import pyhmmer
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    files = []
    for source in sources:
        path = Path(source["path"]).resolve()
        stat = path.stat()
        files.append(dict(source, path=str(path), size=stat.st_size, mtime_ns=stat.st_mtime_ns))
    signature = hashlib.sha256(json.dumps(
        {"format": 1, "pyhmmer": pyhmmer.__version__, "sources": files}, sort_keys=True).encode()).hexdigest()
    manifest_path = output / "database.json"
    if manifest_path.is_file() and (output / "models.hmm").is_file() and (output / "aliases.tsv").is_file():
        previous = json.loads(manifest_path.read_text())
        if previous.get("signature") == signature:
            return previous
    started = time.monotonic()
    fingerprints = {}
    total = 0
    per_source = []
    models_tmp = output / "models.hmm.tmp"
    aliases_tmp = output / "aliases.tsv.tmp"
    with models_tmp.open("wb") as models, aliases_tmp.open("w", newline="") as aliases:
        writer = csv.DictWriter(aliases, fieldnames=ALIAS_FIELDS, delimiter="\t")
        writer.writeheader()
        for source_index, source in enumerate(files):
            count = 0
            with pyhmmer.plan7.HMMFile(source["path"]) as hmms:
                for model_index, hmm in enumerate(hmms):
                    fingerprint = model_digest(hmm)
                    name = hmm.name.decode()
                    accession = hmm.accession.decode() if hmm.accession else ""
                    model_id = fingerprints.get(fingerprint)
                    if model_id is None:
                        model_id = "H" + fingerprint
                        fingerprints[fingerprint] = model_id
                        hmm.name = model_id.encode()
                        hmm.write(models, binary=True)
                    writer.writerow({"model_id": model_id, "tool": source["tool"],
                        "category": source["category"], "source_index": source_index,
                        "model_index": model_index, "name": name, "accession": accession})
                    count += 1
            per_source.append(dict(source, models=count))
            total += count
    os.replace(models_tmp, output / "models.hmm")
    os.replace(aliases_tmp, output / "aliases.tsv")
    manifest = {"format": 1, "signature": signature, "pyhmmer": pyhmmer.__version__,
                "source_models": total, "unique_models": len(fingerprints),
                "duplicate_models_avoided": total - len(fingerprints), "sources": per_source,
                "elapsed_seconds": round(time.monotonic() - started, 3)}
    _json_write(manifest_path, manifest)
    return manifest


def search_library(library, proteins, output, threads=1, cpu_budget=None):
    import pyhmmer
    library, proteins, output = Path(library), Path(proteins), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((library / "database.json").read_text())
    signature = {"library": manifest["signature"], "proteins_sha256": file_digest(proteins),
                 "pyhmmer": pyhmmer.__version__, "options": SEARCH_OPTIONS}
    receipt = output / "search.json"
    if receipt.is_file() and (output / "hits.tsv").is_file() and (output / "blocks.json").is_file():
        previous = json.loads(receipt.read_text())
        if previous.get("status") == "completed" and previous.get("signature") == signature:
            return previous
    started = time.monotonic()
    summary = {"status": "running", "signature": signature,
               "target_deduplication": False, "threads": threads}
    _json_write(receipt, summary)
    try:
        if proteins.stat().st_size:
            with pyhmmer.easel.SequenceFile(str(proteins), digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as fasta:
                targets = fasta.read_block()
        else:
            targets = pyhmmer.easel.DigitalSequenceBlock(pyhmmer.easel.Alphabet.amino())
        count = 0
        blocks = {}
        worker_pool = {}
        temporary = output / "hits.tsv.tmp"
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=HIT_FIELDS, delimiter="\t")
            writer.writeheader()
            if targets:
                with pyhmmer.plan7.HMMFile(str(library / "models.hmm")) as queries:
                    from .elastic_hmm import HMMSearch
                    search = HMMSearch(queries, targets, threads, cpu_budget, **SEARCH_OPTIONS)
                    for hits in search:
                        offset, local_count = handle.tell(), 0
                        for hit in hits:
                            domains = []
                            for domain in hit.domains:
                                aln = domain.alignment
                                domains.append({"score": domain.score, "bias": domain.bias,
                                    "c_evalue": domain.c_evalue, "i_evalue": domain.i_evalue,
                                    "reported": domain.reported, "included": domain.included,
                                    "hmm_from": aln.hmm_from, "hmm_to": aln.hmm_to,
                                    "target_from": aln.target_from, "target_to": aln.target_to,
                                    "env_from": domain.env_from, "env_to": domain.env_to})
                            writer.writerow({"model_id": hits.query_name.decode(), "protein_id": hit.name.decode(),
                                "score": hit.score, "evalue": hit.evalue, "pvalue": hit.pvalue,
                                "bias": hit.bias, "reported": int(hit.reported), "included": int(hit.included),
                                "Z": hits.Z, "domZ": hits.domZ, "domains": json.dumps(domains, separators=(",", ":"))})
                            count += 1
                            local_count += 1
                        if local_count:
                            blocks[hits.query_name.decode()] = {"offset": offset, "rows": local_count}
                    worker_pool = search.stats
        os.replace(temporary, output / "hits.tsv")
        _json_write(output / "blocks.json", blocks)
        summary.update({"status": "completed", "target_orfs": len(targets), "hit_rows": count,
                        "worker_pool": worker_pool,
                        "unique_models": manifest["unique_models"], "elapsed_seconds": round(time.monotonic() - started, 3)})
        _json_write(receipt, summary)
        return summary
    except Exception as exc:
        summary.update(status="failed", error=str(exc))
        _json_write(receipt, summary)
        raise


def source_hits(library, search_output, tool):
    """Restore native database/model iteration order before native tie-breaking."""
    blocks = json.loads((Path(search_output) / "blocks.json").read_text())
    with (Path(library) / "aliases.tsv").open() as aliases, (Path(search_output) / "hits.tsv").open() as hits:
        for alias in csv.DictReader(aliases, delimiter="\t"):
            if alias["tool"] == tool:
                block = blocks.get(alias["model_id"])
                if block is None:
                    continue
                hits.seek(block["offset"])
                reader = csv.DictReader((hits.readline() for _ in range(block["rows"])),
                                        fieldnames=HIT_FIELDS, delimiter="\t")
                for row in reader:
                    yield dict(row, hmm_id=alias["name"], category=alias["category"])


def export_virsorter_hits(library, search_output, output, protein_aliases=None):
    """The fork's native sequence-level best hit, after source filtering."""
    best = {}
    for row in source_hits(library, search_output, "virsorter2"):
        if not int(row["included"]):
            continue
        protein = row["protein_id"]
        if protein not in best or float(row["score"]) > float(best[protein]["score"]):
            best[protein] = row
    temporary = Path(output).with_name(Path(output).name + ".tmp")
    with temporary.open("w") as handle:
        for protein, row in best.items():
            name = protein_aliases.get(protein, protein) if protein_aliases else protein
            handle.write("{}\t{}\t{}\t{}\n".format(name, row["category"], row["hmm_id"], row["score"]))
    os.replace(temporary, output)
    return best


def viralverify_features(library, search_output, gene_to_contig):
    """Keep repeated native HMM tokens; the NBC sums their log frequencies."""
    features = {}
    for row in source_hits(library, search_output, "viralverify"):
        if int(row["included"]):
            contig = gene_to_contig[row["protein_id"]]
            features.setdefault(contig, []).append(row["hmm_id"])
    return features


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    prepare = sub.add_parser("prepare")
    prepare.add_argument("--virsorter-db", required=True)
    prepare.add_argument("--viralverify-hmm", required=True)
    prepare.add_argument("--output", required=True)
    search = sub.add_parser("search")
    search.add_argument("--library", required=True)
    search.add_argument("--proteins", required=True)
    search.add_argument("--output", required=True)
    search.add_argument("--threads", type=int, default=1)
    search.add_argument("--cpu-budget", help="Live CPU allocation written by the discovery scheduler")
    args = parser.parse_args(argv)
    if args.command == "prepare":
        result = prepare_library(database_sources(args.virsorter_db, args.viralverify_hmm), args.output)
    else:
        result = search_library(args.library, args.proteins, args.output, args.threads, args.cpu_budget)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
