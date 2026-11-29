"""Shared Pyrodigal-gv proteins and explicit original-contig coordinates."""
import csv
import hashlib
import io
import json
import os
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import threading
from pathlib import Path

from Bio import SeqIO

from .shared_io import file_digest, write_json as _json_write, link_input


GENE_FIELDS = ["protein_id", "contig_id", "gene_index", "start", "end", "strand", "partial",
               "start_type", "rbs_motif", "rbs_spacer", "genetic_code", "gc_cont", "profile"]
CONTIG_FIELDS = ["contig_id", "length_bp", "gc_fraction", "n_fraction", "terminal_repeat_bp", "topology"]


def predictor_namespace():
    import pyrodigal_gv
    import pyrodigal
    return {"pyrodigal_gv": pyrodigal_gv.__version__, "pyrodigal": pyrodigal.__version__,
            "meta": True, "mask": True, "implementation": file_digest(__file__)}


def terminal_repeat(sequence, minimum=20, maximum=1000):
    """Exact DTR evidence only; an annotation does not assert circularity."""
    upper = min(maximum, len(sequence) // 2)
    for length in range(upper, minimum - 1, -1):
        head = sequence[:length]
        if set(head) <= set("ACGT") and len(set(head)) > 1 and sequence.endswith(head):
            return length
    return 0


def read_gene_table(bundle):
    with (Path(bundle) / "genes.tsv").open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def validate_bundle(bundle, fasta):
    bundle = Path(bundle)
    receipt = json.loads((bundle / "genes.json").read_text())
    if receipt.get("status") != "completed" or receipt["input_sha256"] != file_digest(fasta):
        raise ValueError("Shared genes do not match the current input contigs: {}".format(fasta))
    return receipt


_finders = threading.local()


def _predict_sequence(sequence):
    import pyrodigal_gv
    if not hasattr(_finders, "finder"):
        _finders.finder = pyrodigal_gv.ViralGeneFinder(meta=True, mask=True)
    genes = _finders.finder.find_genes(sequence)
    profile = str(genes.metagenomic_bin.description) if genes.metagenomic_bin else ""
    return [{"gene_index": index, "start": gene.begin, "end": gene.end,
             "strand": gene.strand, "partial": "{}{}".format(int(gene.partial_begin), int(gene.partial_end)),
             "start_type": gene.start_type, "rbs_motif": gene.rbs_motif, "rbs_spacer": gene.rbs_spacer,
             "genetic_code": gene.translation_table, "gc_cont": gene.gc_cont, "profile": profile,
             "sequence": gene.translate(include_stop=False), "score": gene.score}
            for index, gene in enumerate(genes, 1)]


def _ordered_predictions(fasta, cache, threads):
    """Bounded prefetch; prediction is parallel, SQLite writes remain ordered."""
    records = iter(SeqIO.parse(fasta, "fasta"))
    queue, in_flight = deque(), {}
    with ThreadPoolExecutor(max_workers=threads) as pool:
        exhausted = False
        while queue or not exhausted:
            while not exhausted and len(queue) < max(1, threads * 2):
                record = next(records, None)
                if record is None:
                    exhausted = True
                    break
                sequence = str(record.seq).upper()
                invalid = set(sequence) - set("ACGTRYSWKMBDHVN")
                if invalid:
                    raise ValueError("Invalid nucleotides in {}: {}".format(record.id, sorted(invalid)))
                digest = hashlib.sha256(sequence.encode()).hexdigest()
                cached, fresh = cache.get(digest), False
                if cached is None:
                    if digest not in in_flight:
                        in_flight[digest] = pool.submit(_predict_sequence, sequence)
                        fresh = True
                    cached = in_flight[digest]
                queue.append((record, sequence, digest, cached, fresh))
            if queue:
                record, sequence, digest, value, fresh = queue.popleft()
                if hasattr(value, "result"):
                    value = value.result()
                    cache[digest] = value
                    in_flight.pop(digest, None)
                yield record, sequence, value, fresh


def prepare_genes(fasta, output, sequence_cache=None, threads=1, allow_empty=False):
    import pyrodigal_gv
    import pyrodigal
    fasta, output = Path(fasta), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    signature = {"input_sha256": file_digest(fasta), "pyrodigal_gv": pyrodigal_gv.__version__,
                 "pyrodigal": pyrodigal.__version__, "meta": True, "mask": True,
                 "coordinate_policy": "original-contig-partial-ends-v1", "implementation": file_digest(__file__)}
    receipt = output / "genes.json"
    if receipt.is_file() and all((output / name).is_file() for name in
            ("proteins.faa", "genes.gff", "genes.tsv", "contigs.tsv", "contigs.fna")):
        previous = json.loads(receipt.read_text())
        if previous.get("status") == "completed" and previous.get("signature") == signature:
            return previous
    _json_write(receipt, dict(signature, signature=signature, status="running"))
    if threads < 1:
        raise ValueError("Gene prediction threads must be positive")
    cache = sequence_cache if sequence_cache is not None else {}
    contig_rows, all_genes = [], []
    names = set()
    inference_count = 0
    files = {name: (output / (name + ".tmp")).open("w") for name in
             ("proteins.faa", "genes.gff")}
    try:
        for seq_index, (record, sequence, cached, fresh) in enumerate(_ordered_predictions(fasta, cache, threads), 1):
            name = record.id
            if name in names or "||" in name or "#" in name:
                raise ValueError("Duplicate or reserved contig ID: {}".format(name))
            names.add(name)
            invalid = set(sequence) - set("ACGTRYSWKMBDHVN")
            if invalid:
                raise ValueError("Invalid nucleotides in {}: {}".format(name, sorted(invalid)))
            dtr = terminal_repeat(sequence)
            contig_rows.append({"contig_id": name, "length_bp": len(sequence),
                "gc_fraction": (sequence.count("G") + sequence.count("C")) / max(1, len(sequence)),
                "n_fraction": sequence.count("N") / max(1, len(sequence)), "terminal_repeat_bp": dtr,
                "topology": "DTR_candidate" if dtr else "unresolved"})
            inference_count += int(fresh)
            gff = files["genes.gff"]
            gff.write('##gff-version 3\n# Sequence Data: seqnum={};seqlen={};seqhdr="{}"\n'.format(
                seq_index, len(sequence), name))
            gff.write("# Model Data: version=pyrodigal-gv-{};run_type=Metagenomic;\n".format(pyrodigal_gv.__version__))
            for item in cached:
                gene = dict(item, contig_id=name, protein_id="{}_{}".format(name, item["gene_index"]))
                attrs = ("ID={}_{};partial={};start_type={};rbs_motif={};rbs_spacer={};genetic_code={};gc_cont={:.3f}").format(
                    seq_index, gene["gene_index"], gene["partial"], gene["start_type"], gene["rbs_motif"],
                    gene["rbs_spacer"], gene["genetic_code"], gene["gc_cont"])
                files["proteins.faa"].write(">{} # {} # {} # {} # {}\n{}\n".format(
                    gene["protein_id"], gene["start"], gene["end"], gene["strand"], attrs, gene["sequence"]))
                gff.write("{}\tpyrodigal-gv\tCDS\t{}\t{}\t{:.2f}\t{}\t0\t{}\n".format(
                    name, gene["start"], gene["end"], gene["score"], "+" if gene["strand"] == 1 else "-", attrs))
                all_genes.append({key: gene[key] for key in GENE_FIELDS})
        if not names and not allow_empty:
            raise ValueError("No input contigs: {}".format(fasta))
        for handle in files.values():
            handle.close()
        for filename, fields, rows in [("genes.tsv", GENE_FIELDS, all_genes), ("contigs.tsv", CONTIG_FIELDS, contig_rows)]:
            with (output / (filename + ".tmp")).open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
        for filename in ("proteins.faa", "genes.gff", "genes.tsv", "contigs.tsv"):
            os.replace(output / (filename + ".tmp"), output / filename)
        link_input(fasta, output / "contigs.fna")
        result = dict(signature, signature=signature, status="completed", contigs=len(names),
                      orfs=len(all_genes), unique_contigs_predicted=inference_count)
        _json_write(receipt, result)
        return result
    except Exception as exc:
        for handle in files.values():
            handle.close()
        _json_write(receipt, dict(signature, signature=signature, status="failed", error=str(exc)))
        raise


def subset_proteins(bundle, fasta, output):
    """Explicit CheckV input: subset by contig identity without calling genes."""
    records = {r.id: str(r.seq).upper() for r in SeqIO.parse(fasta, "fasta")}
    original = {r.id: str(r.seq).upper() for r in SeqIO.parse(Path(bundle) / "contigs.fna", "fasta")}
    if any(name not in original or sequence != original[name] for name, sequence in records.items()):
        raise ValueError("CheckV input sequences differ from the shared coordinate reference")
    table = {row["protein_id"]: row for row in read_gene_table(bundle)}
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as handle:
        for record in SeqIO.parse(Path(bundle) / "proteins.faa", "fasta"):
            if table[record.id]["contig_id"] in records:
                SeqIO.write(record, handle, "fasta")


def virsorter_view(bundle, output):
    """Restore native VirSorter2 suffixes without predicting or translating."""
    bundle, output = Path(bundle), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    table = {row["protein_id"]: row for row in read_gene_table(bundle)}
    aliases = {name: "{}||rbs:common_{}".format(row["contig_id"], row["gene_index"]) for name, row in table.items()}
    signature = {"sources": {name: file_digest(bundle / name) for name in
                             ("proteins.faa", "genes.gff", "genes.tsv", "contigs.fna")},
                 "implementation": file_digest(__file__)}
    receipt = output / "view.json"
    expected = ("proteins.faa", "genes.gff", "contigs.fna", "lengths.tsv")
    if receipt.is_file():
        previous = json.loads(receipt.read_text())
        if previous.get("signature") == signature and all((output / name).is_file() and
                previous.get("outputs", {}).get(name) == file_digest(output / name) for name in expected):
            return aliases
    with (output / "proteins.faa.tmp").open("w") as handle:
        for record in SeqIO.parse(bundle / "proteins.faa", "fasta"):
            record.description = aliases[record.id] + record.description[len(record.id):]
            record.id = aliases[record.id]
            record.name = record.id
            SeqIO.write(record, handle, "fasta")
    with (output / "contigs.fna.tmp").open("w") as handle, (output / "lengths.tsv.tmp").open("w") as lengths:
        for record in SeqIO.parse(bundle / "contigs.fna", "fasta"):
            name = record.id
            # Native classification reads the topology token after the ID.
            # The common coordinate policy keeps the original reference and
            # partial ends, rather than applying VS's circular extension.
            handle.write(">{}||rbs:common linear\n{}\n".format(name, str(record.seq)))
            lengths.write("{}\t{}\n".format(name, len(record.seq)))
    with (bundle / "genes.gff").open() as source, (output / "genes.gff.tmp").open("w") as dest:
        for line in source:
            if line.startswith("# Sequence Data:"):
                before, name, after = line.split('"', 2)
                line = before + '"' + name + '||rbs:common"' + after
            elif not line.startswith("#"):
                name, rest = line.split("\t", 1)
                line = name + "||rbs:common\t" + rest
            dest.write(line)
    for name in ("proteins.faa", "genes.gff", "contigs.fna", "lengths.tsv"):
        os.replace(output / (name + ".tmp"), output / name)
    _json_write(receipt, {"signature": signature, "outputs": {name: file_digest(output / name) for name in expected}})
    return aliases
