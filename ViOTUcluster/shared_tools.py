"""Explicit shared-input scientific entry points; no Snakemake or method replacement."""
import argparse
import csv
import json
import math
from functools import lru_cache
import os
from pathlib import Path
import sys

from .shared_genes import read_gene_table, subset_proteins, validate_bundle
from .shared_hmm import viralverify_features, file_digest, _json_write
from .shared_io import link_input


@lru_cache(maxsize=4)
def _frequencies(path, digest):
    frequencies = {}
    with Path(path).open() as handle:
        for line in handle:
            fields = line.split()
            if fields:
                frequencies[fields[0]] = list(map(float, fields[4:8]))
    return frequencies


def classify_viralverify(features, contigs, frequency_table, output, sample, threshold=7):
    """The existing project PyHMMER variant's frequency classifier."""
    frequencies = _frequencies(str(Path(frequency_table).resolve()), file_digest(frequency_table))
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    result = []
    for contig in contigs:
        name = contig["contig_id"]
        tokens = features.get(name, [])
        plasmid, chromosome, viral, combined = [0.0] * 4
        for token in tokens:
            if token in frequencies:
                p, c, v, b = frequencies[token]
                plasmid += math.log(p)
                chromosome += math.log(c)
                viral += math.log(v)
                combined += math.log(b)
        if not tokens:
            prediction, score = "Uncertain - too short", "-"
        elif viral - combined > threshold:
            prediction, score = "Virus", "{:.2f}".format(viral - combined)
        elif viral - combined > -threshold:
            prediction = "Uncertain - viral or bacterial" if len(tokens) > 2 else "Uncertain - too short"
            score = "{:.2f}".format(viral - combined)
        elif plasmid - chromosome > threshold:
            prediction, score = "Plasmid", "{:.2f}".format(plasmid - chromosome)
        elif chromosome - plasmid > threshold:
            prediction, score = "Chromosome", "{:.2f}".format(plasmid - chromosome)
        else:
            prediction, score = "Uncertain - plasmid or chromosomal", "{:.2f}".format(plasmid - chromosome)
        circular = "+" if int(contig["terminal_repeat_bp"]) else "-"
        if prediction == "Uncertain - too short" and (int(contig["length_bp"]) > 3000 or circular == "+"):
            prediction = "Uncertain - viral or bacterial"
        result.append([name, prediction, int(contig["length_bp"]), circular, score, " ".join(tokens)])
    with (output / (sample + "_result_table.csv")).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Contig name", "Prediction", "Length", "Circular", "Score", "Pfam hits"])
        writer.writerows(result)
    with (output / (sample + "_feature_table.txt")).open("w") as handle:
        for name, tokens in features.items():
            handle.write(name + "\t" + " ".join(tokens) + "\n")
    return result


def run_viralverify(bundle, library, search, frequency_table, output, sample):
    output = Path(output)
    marker = output / "shared_input.json"
    signature = {"genes": file_digest(Path(bundle) / "genes.tsv"),
                 "contigs": file_digest(Path(bundle) / "contigs.tsv"),
                 "library": json.loads((Path(library) / "database.json").read_text())["signature"],
                 "search": json.loads((Path(search) / "search.json").read_text())["signature"],
                 "frequency_table": file_digest(frequency_table), "implementation": file_digest(__file__),
                 "hmm_processing": file_digest(Path(__file__).with_name("shared_hmm.py"))}
    expected = [sample + "_result_table.csv", sample + "_feature_table.txt"]
    if marker.is_file():
        previous = json.loads(marker.read_text())
        if (previous.get("signature") == signature and previous.get("status") == "completed" and all(
                (output / name).is_file() and previous.get("outputs", {}).get(name) == file_digest(output / name)
                for name in expected)):
            with (output / expected[0]).open() as handle:
                rows = list(csv.reader(handle))[1:]
            for row in rows:
                row[2] = int(row[2])
            return rows
    genes = read_gene_table(bundle)
    features = viralverify_features(library, search, {row["protein_id"]: row["contig_id"] for row in genes})
    with (Path(bundle) / "contigs.tsv").open() as handle:
        contigs = list(csv.DictReader(handle, delimiter="\t"))
    result = classify_viralverify(features, contigs, frequency_table, output, sample)
    _json_write(marker, {
        "status": "completed", "signature": signature,
        "outputs": {name: file_digest(output / name) for name in expected},
        "tool": "viralVerify project PyHMMER variant", "genes": str(Path(bundle).resolve()),
        "hmm_search": str(Path(search).resolve()), "frequency_table": str(Path(frequency_table).resolve()),
        "frequency_table_sha256": file_digest(frequency_table), "contigs": len(result),
        "gene_prediction_calls": 0, "hmm_search_calls": 0})
    return result


def run_genomad(bundle, argv):
    from .native_inputs import run_genomad as execute
    return execute(bundle, argv)


def run_checkv(bundle, argv):
    from .native_inputs import run_checkv as execute
    return execute(bundle, argv)


def run_virsorter(bundle, tax, runtime, argv):
    from .virsorter_native import run_virsorter as execute
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["run"])
    parser.add_argument("-w", required=True)
    parser.add_argument("-i", required=True)
    parser.add_argument("--include-groups", default="dsDNAphage,ssDNA")
    parser.add_argument("-j", type=int, default=1)
    parser.add_argument("target", nargs="?", default="all")
    parser.add_argument("--min-score", type=float, default=.5)
    parser.add_argument("--min-length", type=int, default=300)
    parser.add_argument("--keep-original-seq", action="store_true")
    parser.add_argument("--use-conda-off", action="store_true")
    parser.add_argument("-d", required=True)
    args = parser.parse_intermixed_args(argv)
    return execute(bundle, tax, args.i, args.w, args.d, args.include_groups, args.j, args.min_score)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", choices=["genomad", "virsorter2", "checkv"])
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--hmm-tax", type=Path)
    parser.add_argument("--runtime", type=Path)
    # Native args follow --, so adapter options can be positioned normally.
    raw = list(sys.argv[1:] if argv is None else argv)
    split = raw.index("--") if "--" in raw else len(raw)
    args = parser.parse_args(raw[:split])
    native_args = raw[split + 1:]
    if args.tool == "genomad":
        run_genomad(args.genes, native_args)
    elif args.tool == "checkv":
        run_checkv(args.genes, native_args)
    else:
        if args.hmm_tax is None or args.runtime is None:
            parser.error("virsorter2 requires --hmm-tax and --runtime")
        run_virsorter(args.genes, args.hmm_tax, args.runtime, native_args)


if __name__ == "__main__":
    main()
