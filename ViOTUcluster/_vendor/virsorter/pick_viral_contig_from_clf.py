# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
import screed
import logging
from .config import set_logger
set_logger()

def main(argv):
    if len(argv) != 4:
        mes = '*** Usage: python {} proba_cutoff <file.clf> <contig.fa>\n'
        sys.stderr.write(mes.format(os.path.basename(argv[0])))
        sys.exit(1)
    cutoff = float(argv[1])
    clf_f = argv[2]
    faa_f = argv[3]
    with open(clf_f) as fp, screed.open(faa_f) as sp:
        d = {}
        for n, line in enumerate(fp):
            line = line.rstrip()
            lis = line.split('\t')
            if n == 0:
                headers = lis
                continue
            seqname = lis[0]
            proba_lis = [float(i) for i in lis[1:]]
            maxi = max(proba_lis)
            if maxi >= cutoff:
                ind = proba_lis.index(maxi)
                group = headers[ind + 1]
                d[seqname] = (group, maxi)
        for rec in sp:
            header = rec.name
            lis = header.split(None, 1)
            name = lis[0]
            try:
                desc = lis[1]
            except IndexError as e:
                mes = '{} in {} does not have shape (linear or circular) info'
                logging.error(mes.format(seqname, seqfile))
                sys.exit(1)
            name = name.rsplit('||', 1)[0]
            if not name in d:
                continue
            group, score = d[name]
            mes = f'>{name}  shape:{desc}||group:{group}||score:{score}\n{rec.sequence}\n'
            sys.stdout.write(mes)
