"""Regression coverage for the measured region-scoring bottleneck."""
import importlib

import pytest


def test_region_predictions_are_batched_without_losing_the_last_partial_batch(tmp_path, monkeypatch):
    pytest.importorskip('screed')
    pytest.importorskip('sklearn')
    import numpy as np
    import pandas as pd
    from ViOTUcluster._vendor.virsorter import classify_trimed as module

    monkeypatch.setattr(module, 'get_feature', lambda *args: [1.0])
    instance = module.clf_trim.__new__(module.clf_trim)
    instance.gff_gen = [(f'NODE_{i}||rbs:common', 3000, 1, 1, 900, '+', '00', 'ATG', .5, 'None') for i in range(513)]
    instance.name2loc_d = {f'NODE_{i}': {'seqname': [f'NODE_{i}||full'], 'loc': [(0, 3000)]} for i in range(513)}
    instance.gff_mat_colnames = ('orf_index', 'start', 'end', 'strand', 'partial', 'start_type', 'gc_cont', 'rbs_motif')
    instance.df_tax_all = pd.DataFrame(columns=['orf_index', 'seqname'])
    instance.tax_by_contig = {}
    instance.d_hallmark_hmm = None
    instance.rbs_cat_d = {}
    instance.group = 'dsDNAphage'
    instance.outfile = str(tmp_path / 'scores.tsv')
    calls = []
    class Model:
        def predict_proba(self, values):
            calls.append(len(values))
            return np.tile([.1, .9], (len(values), 1))
    instance.model = Model()
    instance.classify_trimmed()
    assert calls == [512, 1]
    rows = (tmp_path / 'scores.tsv').read_text().splitlines()
    assert [row.split('\t')[0] for row in rows[1:]] == [f'NODE_{i}||full' for i in range(513)]


def test_outer_cpu_budget_never_becomes_tiny_prediction_tree_threads(monkeypatch):
    pytest.importorskip('screed')
    pytest.importorskip('sklearn')
    monkeypatch.setenv('VIOTU_WORKER_THREADS', '23')
    for name in ('provirus', 'classify_trimed', 'classify'):
        module = importlib.import_module('ViOTUcluster._vendor.virsorter.' + name)
        assert module.CLASSIFY_THREADS == 1
