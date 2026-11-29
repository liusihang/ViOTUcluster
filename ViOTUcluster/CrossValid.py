#!/usr/bin/env python3
import os
import pandas as pd
import sys
import argparse
import re

from .hallmark import read_hallmark_counts

def find_file(directory, filename):
    """Find a file in the given directory and its subdirectories."""
    for root, dirs, files in os.walk(directory):
        if filename in files:
            return os.path.join(root, filename)
    return None

def read_and_filter_virsorter2(file_path, concentration_type):
    """Read and filter Virsorter2 data based on concentration type."""
    data = pd.read_csv(file_path, sep='\t')
    if concentration_type == "non-concentration":
        filtered_data = data[
            ((data['max_score'] >= 0.95) & (data['hallmark'] >= 1)) |
            ((data['hallmark'] == 0) & (data['max_score'] > 0.99) & (data['max_score_group'] != 'ssDNA')) |
            ((data['max_score_group'] == 'ssDNA') & (data['max_score'] > 0.995) & (data['hallmark'] == 0))
        ]
    else:
        filtered_data = data[
            (data['max_score'] >= 0.90) & (data['hallmark'] >= 1)
        ]
    # Process sequence names
    filtered_data.iloc[:, 0] = filtered_data.iloc[:, 0].apply(lambda x: x.split('||')[0] if pd.notnull(x) else x)
    return filtered_data.iloc[:, 0]

def read_and_filter_genomad(path, input_file, concentration_type):
    """Read and filter Genomad data based on concentration type."""
    filename = f"{input_file}_virus_summary.tsv"
    found_path = find_file(path, filename)
    data = pd.read_csv(found_path, sep='\t')
    if concentration_type == "non-concentration":
        filtered_data = data[
            ((data['virus_score'] > 0.8) & (data['n_hallmarks'] >= 1) & (data['fdr'] <= 0.05)) |
            ((data['n_hallmarks'] == 0) & (data['virus_score'] > 0.995) & (data['fdr'] <= 0.05))
        ]
    else:
        filtered_data = data[(data['virus_score'] > 0.7) & (data['fdr'] <= 0.05)]
    # Process sequence names
    filtered_data.iloc[:, 0] = filtered_data.iloc[:, 0].apply(lambda x: x.split('||')[0] if pd.notnull(x) else x)
    return filtered_data.iloc[:, 0]

def read_and_filter_viralverify(path, input_file):
    """Read and filter ViralVerify data to include only virus predictions."""
    filename = f"{input_file}_result_table.csv"
    found_path = find_file(path, filename)
    data = pd.read_csv(found_path)
    filtered_data = data[data['Prediction'] == "Virus"]
    # Process sequence names
    filtered_data.iloc[:, 0] = filtered_data.iloc[:, 0].apply(lambda x: x.split('||')[0] if pd.notnull(x) else x)
    return filtered_data.iloc[:, 0]

def read_and_filter_viralverify_nonviral(path, input_file):
    """Read and filter ViralVerify data to include non-viral predictions."""
    filename = f"{input_file}_result_table.csv"
    found_path = find_file(path, filename)
    data = pd.read_csv(found_path)
    filtered_data = data[data['Prediction'].isin(["Plasmid", "Chromosome", "Uncertain - plasmid or chromosomal"])]
    # Process sequence names
    filtered_data.iloc[:, 0] = filtered_data.iloc[:, 0].apply(lambda x: x.split('||')[0] if pd.notnull(x) else x)
    return set(filtered_data.iloc[:, 0])

def read_plasmid_data(path, input_file):
    """Read and extract plasmid sequences from Genomad data."""
    filename = f"{input_file}_plasmid_summary.tsv"
    found_path = find_file(path, filename)
    if found_path:
        data = pd.read_csv(found_path, sep='\t')
        plasmid_sequences = data.iloc[:, 0].apply(lambda x: x.split('||')[0] if pd.notnull(x) else x)
        return set(plasmid_sequences)
    return set()

def merge_lists(*args):
    """Merge multiple lists into a unique set."""
    combined_set = set().union(*[set(list_) for list_ in args])
    return pd.Series(list(combined_set))

def find_common_elements(*args):
    """Find common elements across multiple lists."""
    sets = [set(list_) for list_ in args]
    common_elements = set.intersection(*sets)
    return pd.Series(list(common_elements))

def select_contigs(genomad, viralverify, virsorter, input_file, output, concentration_type,
                   capsid_hallmarks=None, contig_ids=None):
    plasmids = read_plasmid_data(genomad, input_file)
    nonviral = read_and_filter_viralverify_nonviral(viralverify, input_file)
    gn = set(read_and_filter_genomad(genomad, input_file, concentration_type))
    vv = set(read_and_filter_viralverify(viralverify, input_file))
    vs = set(read_and_filter_virsorter2(os.path.join(virsorter, "final-viral-score.tsv"), concentration_type))
    if contig_ids is not None:
        known = set(contig_ids)
        def original(name):
            if name in known:
                return name
            parent = re.sub(r'\|provirus_\d+_\d+$', '', name)
            if parent not in known:
                raise ValueError("Caller sequence has no source contig: " + name)
            return parent
        gn, vv, vs, plasmids, nonviral = [set(map(original, items)) for items in (gn, vv, vs, plasmids, nonviral)]
    # All discovery tools contribute equally; sample modes change thresholds
    # and exclusions, not whether a caller participates in the union.
    baseline_raw = gn | vv | vs
    excluded = plasmids if concentration_type == "concentration" else plasmids | nonviral
    baseline = baseline_raw - excluded
    counts = read_hallmark_counts(capsid_hallmarks)
    if contig_ids is not None and set(counts) - known:
        raise ValueError("Capsid evidence contains contigs outside the current input")
    capsid_positive = {name for name, count in counts.items() if count > 0}
    selected = (baseline_raw | capsid_positive) - excluded
    pd.DataFrame({"Sequence Id": sorted(selected)}).to_csv(
        os.path.join(output, f"{input_file}_viral_predictionsList.csv"), index=False)
    if capsid_hallmarks is not None:
        evidence = []
        for name in sorted(gn | vv | vs | set(counts) | excluded):
            reason = ("excluded_plasmid" if name in plasmids else "excluded_nonviral") if name in excluded else (
                "baseline" if name in baseline else "added_capsid_hallmark" if name in selected else "not_selected")
            evidence.append({"contig_id": name, "genomad_pass": int(name in gn),
                "viralverify_pass": int(name in vv), "virsorter2_pass": int(name in vs),
                "esmcapsid_hallmark": int(name in capsid_positive), "capsid_count": counts.get(name, 0),
                "baseline_selected": int(name in baseline), "selected": int(name in selected), "decision": reason})
        pd.DataFrame(evidence, columns=["contig_id", "genomad_pass", "viralverify_pass", "virsorter2_pass",
            "esmcapsid_hallmark", "capsid_count", "baseline_selected", "selected", "decision"]).to_csv(
                os.path.join(output, f"{input_file}_viral_evidence.tsv"), sep="\t", index=False)
    return selected


def main(argv=None):
    parser = argparse.ArgumentParser(description="Combine viral callers and optional ESMCapsid-S hallmarks")
    for name in ("genomad", "viralverify", "virsorter", "input_file", "output"):
        parser.add_argument(name)
    parser.add_argument("concentration_type", choices=["concentration", "non-concentration"])
    parser.add_argument("--capsid-hallmarks")
    args = parser.parse_args(argv)
    select_contigs(args.genomad, args.viralverify, args.virsorter, args.input_file,
                   args.output, args.concentration_type, args.capsid_hallmarks)
    return 0


if __name__ == "__main__":
    sys.exit(main())
