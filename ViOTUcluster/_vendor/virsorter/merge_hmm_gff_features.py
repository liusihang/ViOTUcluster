# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
from .config import get_default_config
DEFAULT_CONFIG = get_default_config()
TOTAL_FEATURE_LIST = list(DEFAULT_CONFIG['TOTAL_FEATURE_LIST'])
SELECT_FEATURE_LIST = list(DEFAULT_CONFIG['SELECT_FEATURE_LIST'])

def main(argv):
    if len(argv) != 3:
        mes = '*** python {} <file.gff.features> <file.hmm.features>\n'
        sys.stderr.write(mes.format(os.path.basename(argv[0])))
        sys.exit(1)
    gff = argv[1]
    hmm = argv[2]
    if hmm == '-':
        hmm = '/dev/stdin'
    d = {}
    with open(hmm) as fp:
        for line in fp:
            if line.startswith('#'):
                continue
            line = line.rstrip()
            lis = line.split('\t', 1)
            name = lis[0]
            tax = lis[1]
            d[name] = tax
    with open(gff) as fp2:
        for line in fp2:
            if line.startswith('#'):
                continue
            line = line.rstrip()
            if line.startswith('seqname'):
                sys.stdout.write('seqname\t{}\n'.format('\t'.join(TOTAL_FEATURE_LIST)))
                continue
            name, other = line.split('\t', 1)
            tax = d[name]
            tax_item_size = len(tax.split('\t'))
            if tax_item_size == 6:
                tax = '{}\t0'.format(tax)
            sys.stdout.write('{}\t{}\n'.format(line, tax))
