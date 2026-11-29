#!/usr/bin/env python
import sys
import pandas as pd
from Bio import SeqIO
import os
import argparse
from pathlib import Path
from .hallmark import read_hallmark_counts

def filter_sequences(tsv_file, fasta_file, capsid_hallmarks=None):
    data = pd.read_csv(tsv_file, sep='\t')
    filter_condition = (data['viral_genes'] == 0) & ((data['host_genes'] > 0) | (data['provirus'] == 'Yes'))
    if capsid_hallmarks is not None:
        # An externally detected capsid is also a viral gene, even when CheckV's
        # HMM annotation has no matching viral gene for this remote protein.
        counts = read_hallmark_counts(capsid_hallmarks)
        capsid_genes = data.iloc[:, 0].map(counts).fillna(0).astype(int)
        filter_condition &= capsid_genes.eq(0)
        decisions = data.copy()
        decisions['esmcapsid_capsid_genes'] = capsid_genes
        decisions['removed'] = filter_condition
        decisions.to_csv(Path(fasta_file).with_name(Path(fasta_file).stem + '_checkv_evidence.tsv'),
                         sep='\t', index=False)
    filtered_ids = set(data[filter_condition].iloc[:, 0])  # 假设第1列是序列ID

    sequences = SeqIO.parse(fasta_file, "fasta")
    filtered_sequences = [seq for seq in sequences if seq.id not in filtered_ids]
    temp_fasta = fasta_file + ".tmp"
    SeqIO.write(filtered_sequences, temp_fasta, "fasta")

    os.replace(temp_fasta, fasta_file)

    print(f"Filtered {len(filtered_ids)} sequences. Output saved to {fasta_file}.")

def main(argv=None):
    parser = argparse.ArgumentParser(description="Filter CheckV host-only contigs with optional S capsid evidence")
    parser.add_argument('tsv_file')
    parser.add_argument('fasta_file')
    parser.add_argument('--capsid-hallmarks')
    args = parser.parse_args(argv)
    filter_sequences(args.tsv_file, args.fasta_file, args.capsid_hallmarks)
    return 0


if __name__ == "__main__":
    sys.exit(main())
