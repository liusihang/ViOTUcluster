"""Seed the DNA prediction cache from already verified common gene bundles."""
import hashlib
import json
from pathlib import Path

from Bio import SeqIO

from .shared_genes import predictor_namespace, read_gene_table
from .shared_io import file_digest
from .screen_exchange import load_screen_input


def seed_shared_predictions(root, prepared, cache):
    root = Path(root)
    namespace = predictor_namespace()
    manifest = load_screen_input(root / "ScreenInput")
    bound = {row["sample"]: row for row in manifest["samples"]}
    seeded = 0
    for sample in prepared["samples"]:
        bundle = root / "SharedGenes" / sample["sample"]
        receipt = json.loads((bundle / "genes.json").read_text())
        signature = receipt.get("signature", {})
        if (receipt.get("status") != "completed" or signature.get("coordinate_policy") != "original-contig-partial-ends-v1"
                or any(signature.get(key) != namespace[key] for key in ("pyrodigal_gv", "pyrodigal", "meta", "mask"))):
            continue
        for name in ("proteins.faa", "genes.tsv"):
            if file_digest(bundle / name) != bound[sample["sample"]]["files"][name]["sha256"]:
                raise ValueError("Public gene source changed after S input was frozen")
        proteins = {record.id: str(record.seq) for record in SeqIO.parse(bundle / "proteins.faa", "fasta")}
        scores = {}
        for line in (bundle / "genes.gff").read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            scores[parts[0], int(parts[3]), int(parts[4]), 1 if parts[6] == "+" else -1] = float(parts[5])
        grouped = {}
        for row in read_gene_table(bundle):
            item = {key: row[key] for key in ("partial", "start_type", "profile")}
            item.update({key: int(row[key]) for key in ("gene_index", "start", "end", "strand", "genetic_code")})
            item.update(rbs_motif=row["rbs_motif"] or None, rbs_spacer=row["rbs_spacer"] or None,
                        gc_cont=float(row["gc_cont"]), sequence=proteins[row["protein_id"]],
                        score=scores[row["contig_id"], item["start"], item["end"], item["strand"]])
            grouped.setdefault(row["contig_id"], []).append(item)
        for record in SeqIO.parse(root / sample["fasta"], "fasta"):
            digest = hashlib.sha256(str(record.seq).upper().encode()).hexdigest()
            if digest not in cache:
                cache[digest] = grouped.get(record.id, [])
                seeded += 1
        cache.commit()
    return seeded
