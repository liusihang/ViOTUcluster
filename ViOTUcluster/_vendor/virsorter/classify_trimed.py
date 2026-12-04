# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
from .models import load_model
from functools import lru_cache
import sys
import os
import warnings
from collections import OrderedDict, Counter
import logging
import screed
import joblib
import click
import sklearn
import numpy as np
import pandas as pd
from .config import get_default_config, set_logger
from .utils import load_rbs_category, df_tax_per_config, parse_hallmark_hmm, parse_gff, extract_feature_gff, get_feature
DEFAULT_CONFIG = get_default_config()
GENE_OVERLAP_MIN = DEFAULT_CONFIG['GENE_OVERLAP_MIN']
CLASSIFY_THREADS = 1
TOTAL_FEATURE_LIST = list(DEFAULT_CONFIG['TOTAL_FEATURE_LIST'])
SELECT_FEATURE_LIST = list(DEFAULT_CONFIG['SELECT_FEATURE_LIST'])
set_logger()


@lru_cache(maxsize=1)
def _trim_tax(path, size, modified):
    table = pd.read_csv(path, sep='\t', header=None, names=['orfname', 'tax', 'hmm', 'score'])
    table['seqname'] = [name.rsplit('_', 1)[0] for name in table['orfname']]
    table['orf_index'] = [int(name.rsplit('_', 1)[1]) for name in table['orfname']]
    return table, dict(tuple(table.groupby('seqname', sort=False)))

class clf_trim:
    """The class to process provirus extraction and trimming full seqs
    """

    def __init__(self, gff_f, tax_f, rbs_cat_f, model_f, full_and_part_seqfile, outfile, hallmark_f=None, group=None):
        """Initialize object

        Args:

            rbs_cat_d (dict): mapping hmm name to gene name and hmmsearch bit score
            cutoff from rbs_cat_d
            gff_f (str): gff file from prodigal
            tax_f (str): info loaded from .tax file (output of extract-feature-from-hmmout.py
            rbs_cat_f (str): file mapping rbs sites and categories (rbs directory of database)
            model_f (str): classifier model file
            full_and_part_seqfile (str): sequence file
            outfile (str): output file

            hallmark_f (str): hallmark gene list file
            group: viral group name

        """
        self.gff_f = gff_f
        self.tax_f = tax_f
        self.rbs_cat_f = rbs_cat_f
        self.model_f = model_f
        self.outfile = outfile
        self.hallmark_f = hallmark_f
        self.full_and_part_seqfile = full_and_part_seqfile
        self.group = group

    def load_data(self):
        self.gff_gen = parse_gff(self.gff_f)
        stat = os.stat(self.tax_f)
        self.df_tax_all, self.tax_by_contig = _trim_tax(os.path.abspath(self.tax_f), stat.st_size, stat.st_mtime_ns)
        self.rbs_cat_d = load_rbs_category(self.rbs_cat_f)
        if self.hallmark_f != None:
            self.d_hallmark_hmm = parse_hallmark_hmm(self.hallmark_f)
        else:
            self.d_hallmark_hmm = None
        self.name2loc_d = {}
        with screed.open(self.full_and_part_seqfile) as sp:
            for rec in sp:
                header = rec.name
                name, desc = header.split(None, 1)
                seqname_ori = name.rsplit('||', 1)[0]
                _d = dict((i.split(':') for i in desc.split('||')))
                seq_len = len(rec.sequence)
                self.name2loc_d.setdefault(seqname_ori, {})
                self.name2loc_d[seqname_ori].setdefault('seqname', [])
                self.name2loc_d[seqname_ori].setdefault('loc', [])
                self.name2loc_d[seqname_ori]['seqname'].append(name)
                self.name2loc_d[seqname_ori]['loc'].append((int(_d.get('start', 0)), int(_d.get('end', seq_len))))
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', category=DeprecationWarning)
            warnings.filterwarnings('ignore', category=FutureWarning)
            model = load_model(self.model_f, CLASSIFY_THREADS)
            try:
                model.named_steps.gs.best_estimator_.set_params(n_jobs=CLASSIFY_THREADS)
            except AttributeError as e:
                model.named_steps.rf.set_params(n_jobs=CLASSIFY_THREADS)
            self.model = model
        self.gff_mat_colnames = ('orf_index', 'start', 'end', 'strand', 'partial', 'start_type', 'gc_cont', 'rbs_motif')

    def process_one_contig(self, seqname, mat, start, end, name):
        """Process a contig

        Args:
            seqname (str): sequence name
            mat (list of list): list of list of info related to genomic
                features

        """
        df_gff = pd.DataFrame(mat, columns=self.gff_mat_colnames)
        sel_orf1 = df_gff['start'] >= start
        sel_orf2 = df_gff['end'] <= end
        df_gff_sel = df_gff.loc[sel_orf1 & sel_orf2, :]
        df_tax = self.tax_by_contig.get(seqname)
        if df_tax is None:
            df_tax = self.df_tax_all.iloc[:0]
        sel = df_tax['orf_index'].isin(set(df_gff_sel['orf_index']))
        df_tax_sel = df_tax.loc[sel, :]
        if self.d_hallmark_hmm != None:
            hmms = df_tax['hmm']
            indice = df_tax['orf_index']
            score_cutoffs = hmms.map(lambda x: self.d_hallmark_hmm.get(x, [np.nan, np.inf])[1], na_action='ignore')
            sel_score = df_tax['score'] > score_cutoffs
            sel_index_w_hallmark = indice.loc[sel_score].tolist()
        else:
            sel_index_w_hallmark = []
        l = get_feature(df_gff_sel, df_tax_sel, self.rbs_cat_d, sel_index_w_hallmark)
        if len(l) == 0:
            return
        self.prediction_rows.append((name, l))
        if len(self.prediction_rows) >= 512:
            self.flush_predictions()

    def flush_predictions(self):
        if self.prediction_rows:
            names, features = zip(*self.prediction_rows)
            probabilities = self.model.predict_proba(features)
            for name, result in zip(names, probabilities):
                self.fw.write('{}\t{}\n'.format(name, result[1]))
            self.prediction_rows.clear()

    def classify_trimmed(self):
        """Iterate through each contigs in gff and boudary list in name2loc_d for each contig to get score
        """
        mat = []
        last_seqname = None
        self.prediction_rows = []
        with open(self.outfile, 'w') as self.fw:
            header_lis = ['seqname', self.group]
            self.fw.write('{}\n'.format('\t'.join(header_lis)))
            for lis in self.gff_gen:
                seqname = lis[0]
                seqname_ori = seqname.rsplit('||', 1)[0]
                if not seqname_ori in self.name2loc_d:
                    continue
                if last_seqname != None and last_seqname != seqname:
                    last_seqname_ori = last_seqname.rsplit('||', 1)[0]
                    name_lis = self.name2loc_d[last_seqname_ori]['seqname']
                    loc_lis = self.name2loc_d[last_seqname_ori]['loc']
                    for name, _lis in zip(name_lis, loc_lis):
                        start, end = _lis
                        self.process_one_contig(last_seqname, mat, start, end, name)
                    mat = []
                    last_seqname = None
                mat.append(lis[2:])
                last_seqname = seqname
            if len(mat) != 0:
                last_seqname_ori = last_seqname.rsplit('||', 1)[0]
                if last_seqname_ori in self.name2loc_d:
                    name_lis = self.name2loc_d[last_seqname_ori]['seqname']
                    loc_lis = self.name2loc_d[last_seqname_ori]['loc']
                    for name, _lis in zip(name_lis, loc_lis):
                        start, end = _lis
                        self.process_one_contig(last_seqname, mat, start, end, name)
            self.flush_predictions()
CONTEXT_SETTINGS = {'help_option_names': ['-h', '--help']}

def main(gff, tax, rbs, model, full_and_part_seqfile, outfile, hallmark, group):
    """
    this function do the following:
        apply a classifier and assign classification score to each seq in combined seqfile of full and partial seqs

    \x0c
    :param hallmark: hallmark gene list file (hallmark-gene.list)
    :param full_and_part_seqfile: full and partial viral seqfile concatenated  with start and end info in header description
    :param group: viral group for classification
    :param gff: .gff file from prodigal
    :param tax: .tax file from extract-feature-from-hmmout.py
    :param rbs: rbs cattory file (rbs-catetory.tsv)
    :param model: classifier model file
    :param outfile: output file for boundary info
    :return: 0 if success else 1
    :rtype: int
    """
    clf_trim_ins = clf_trim(gff, tax, rbs, model, full_and_part_seqfile, outfile, hallmark_f=hallmark, group=group)
    clf_trim_ins.load_data()
    clf_trim_ins.classify_trimmed()
