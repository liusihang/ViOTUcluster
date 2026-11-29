# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
from .models import load_model
import sys
import os
import pandas as pd
import numpy as np
import warnings
import joblib
from .config import get_default_config
DEFAULT_CONFIG = get_default_config()
TOTAL_FEATURE_LIST = list(DEFAULT_CONFIG['TOTAL_FEATURE_LIST'])
SELECT_FEATURE_LIST = list(DEFAULT_CONFIG['SELECT_FEATURE_LIST'])
CLASSIFY_THREADS = int(os.environ.get('VIOTU_WORKER_THREADS', '1'))
np.random.seed(seed=99)
cpu = CLASSIFY_THREADS

def main(argv):
    """ classify seqs as viral or nonviral based on features.

    Example:
        python classify.py <all.pdg.ftr> <model> label <out.tsv>

        <all.pdg.ftr>: feature file
        <model>: RandomForest model trained for a viral group
        label: viral group name
        <out.tsv>: tab delimited file with first col as seqname, second
            col as probability of being viral

    """
    if len(argv) != 5:
        mes = '*** Usage: python {} <all.pdg.ftr> <model> label <out.tsv>\n'
        sys.stderr.write(mes.format(os.path.basename(argv[0])))
        sys.exit(1)
    ftr_f = argv[1]
    model_f = argv[2]
    label = argv[3]
    outfile = argv[4]
    X = pd.read_csv(ftr_f, sep='\t', header=0, index_col=0)
    if len(X) == 0:
        cols = ['seqname', label]
        with open(outfile, 'w') as fw:
            fw.write('{}\n'.format('\t'.join(cols)))
            sys.exit(0)
    X = X.loc[:, SELECT_FEATURE_LIST]
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', category=DeprecationWarning)
        warnings.filterwarnings('ignore', category=FutureWarning)
        model = load_model(model_f, CLASSIFY_THREADS)
        try:
            model.named_steps.gs.best_estimator_.set_params(n_jobs=cpu)
        except AttributeError as e:
            model.named_steps.rf.set_params(n_jobs=cpu)
        pred_prob = model.predict_proba(X)
        labels = model.classes_
        df = pd.DataFrame(pred_prob, columns=labels, index=X.index)
        df = df.rename({0: 'nonviral', 1: label}, axis=1, errors='raise')
        df = df.drop('nonviral', axis=1)
        df.to_csv(outfile, sep='\t', index_label='seqname')
