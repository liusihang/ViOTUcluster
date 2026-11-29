# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
import warnings
from collections import OrderedDict, Counter
import logging
import click
import numpy as np
import pandas as pd
from .config import get_default_config, set_logger
from .utils import load_rbs_category, df_tax_per_config, parse_hallmark_hmm, parse_gff, extract_feature_gff, get_feature, GFF_FEATURE_LIST, GFF_PARSER_COLS
DEFAULT_CONFIG = get_default_config()
GFF_FEATURE_LIST = list(GFF_FEATURE_LIST)
set_logger()

class gff_ftr:
    """The class to process provirus extraction and trimming full seqs
    """

    def __init__(self, gff_f, rbs_cat_f, outfile):
        """Initialize object

        Args:
            gff_f (str): gff file from prodigal
            rbs_cat_f (str): file mapping rbs sites and categories (rbs directory of database)
            outfile (str): output file

        """
        self.gff_f = gff_f
        self.rbs_cat_f = rbs_cat_f
        self.outfile = outfile

    def load_data(self):
        self.gff_gen = parse_gff(self.gff_f)
        self.rbs_cat_d = load_rbs_category(self.rbs_cat_f)
        self.gff_mat_colnames = GFF_PARSER_COLS[2:]

    def process_one_contig(self, seqname, mat):
        """Process a contig

        Args:
            seqname (str): sequence name
            mat (list of list): list of list of info related to genomic
                features

        """
        df_gff = pd.DataFrame(mat, columns=self.gff_mat_colnames)
        l = extract_feature_gff(df_gff, self.rbs_cat_d)
        if len(l) != 0:
            l = [str(i) for i in l]
            self.fw.write('{}\t{}\n'.format(seqname, '\t'.join(l)))

    def extract_gff_ftr(self):
        """Iterate through each contigs in gff and boudary list in name2loc_d for each contig to get score
        """
        mat = []
        last_seqname = None
        with open(self.outfile, 'w') as self.fw:
            header_lis = GFF_FEATURE_LIST
            self.fw.write('seqname\t{}\n'.format('\t'.join(header_lis)))
            for lis in self.gff_gen:
                seqname = lis[0]
                if last_seqname != None and last_seqname != seqname:
                    self.process_one_contig(last_seqname, mat)
                    mat = []
                    last_seqname = None
                mat.append(lis[2:])
                last_seqname = seqname
            if len(mat) != 0:
                self.process_one_contig(last_seqname, mat)
CONTEXT_SETTINGS = {'help_option_names': ['-h', '--help']}

def main(gff, rbs, outfile):
    """
    this function do the following:
        apply a classifier and assign classification score to each seq in combined seqfile of full and partial seqs

    \x0c
    :param rbs: rbs cattory file (rbs-catetory.tsv)
    :param gff: .gff file from prodigal
    :param outfile: feature from gff
    :return: 0 if success else 1
    :rtype: int
    """
    gff_ftr_ins = gff_ftr(gff, rbs, outfile)
    gff_ftr_ins.load_data()
    gff_ftr_ins.extract_gff_ftr()
