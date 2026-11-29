# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
import pandas as pd

def main(argv):
    if len(argv) != 3:
        mes = '[INFO] Usage: python {} <final-viral-boundary.tsv.tmp> <final-viral-score.tsv>\n'
        sys.stderr.write(mes.format(os.path.basename(argv[0])))
        sys.exit(1)
    bdy_f = argv[1]
    score_f = argv[2]
    df1 = pd.read_csv(bdy_f, sep='\t', header=0)
    df2 = pd.read_csv(score_f, sep='\t', header=0)
    _d = {'seqname': 'seqname_new', 'max_score': 'final_max_score', 'max_score_group': 'final_max_score_group'}
    df2_sel = df2.loc[:, list(_d.keys())]
    df2_sel = df2_sel.rename(_d, axis=1)
    df_new = df1.merge(df2_sel, how='inner', on='seqname_new')
    df_new.to_csv(sys.stdout, sep='\t', header=True, index=False, na_rep='NA')
