# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
import screed

def main(argv):
    """Add suffix to sequence name and keep description in header

    Example:
        python add-suffix-seqname.py <config.fa> suffix

    argv[1]: contig sequence file
    argv[2]: suffix
    output to stdout

    """
    if len(argv) != 3:
        mes = '*** Usage: python {} <contig.fa> suffix\n'
        sys.stderr.write(mes.format(os.path.basename(argv[0])))
        sys.exit(1)
    infile = argv[1]
    suffix = argv[2]
    with screed.open(infile) as sp:
        for rec in sp:
            header = rec.name
            lis = header.split(None, 1)
            name = lis[0]
            try:
                desc = lis[1]
            except IndexError as e:
                desc = ''
            seq = rec.sequence
            sys.stdout.write('>{}{}  {}\n{}\n'.format(name, suffix, desc, seq))
