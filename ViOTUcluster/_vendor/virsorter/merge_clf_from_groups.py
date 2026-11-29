# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
import pandas as pd

def main(argv):
    """Merge classification results from different viral groups

    Example:
        python merge-clf-from-groups.py <outfile> <A.clf> <B.clf> ..

        <outfile>: merged classifcation results showing probability of being
            viral with different classifers
        <A.clf> ..: list of classifications results from viral groups

    """
    if len(argv) < 3:
        mes = '*** Usage: python {} <outfile> <A.clf> <B.clf> ..\n'
        sys.stderr.write(mes.format(os.path.basename(argv[0])))
        sys.exit(1)
    outfile = argv[1]
    clf_lis = argv[2:]
    cnt = 0
    for clf in clf_lis:
        df = pd.read_csv(clf, sep='\t', header=0)
        seqname_lis = df['seqname']
        seqname_lis_new = [i.rsplit('||', 1)[0] for i in seqname_lis]
        df['seqname'] = seqname_lis_new
        if cnt == 0:
            merged = df
        else:
            merged = pd.merge(prev, df, on='seqname', how='outer')
        prev = merged
        cnt += 1
    merged.index = merged['seqname']
    merged = merged.drop(['seqname'], axis=1)
    merged.to_csv(outfile, sep='\t', na_rep='NaN', index_label='seqname', float_format='%.3f')
