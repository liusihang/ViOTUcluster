# Derived from VirSorter2 (Guo et al.), GPL-2.0.
# Source: liusihang/VirSorter2-pyhmmerAcc, deployed fixed 75e9b70 lineage.
# Changes: callable arguments, relative imports, shared model cache; see SOURCES.json.
import sys
import os
import screed
import logging
import pandas as pd
import click
from .config import get_default_config, set_logger
from .utils import FASTA_DESC_FORMAT_TEMPLATE
DEFAULT_CONFIG = get_default_config()
set_logger()

def get_fasta_desc_d(ser, shape):
    d_desc = {}
    trim_start_ind = ser.loc['trim_orf_index_start']
    trim_end_ind = ser.loc['trim_orf_index_end']
    trim_start_bp = ser.loc['trim_bp_start']
    trim_end_bp = ser.loc['trim_bp_end']
    full_start_ind = ser.loc['full_orf_index_start']
    full_end_ind = ser.loc['full_orf_index_end']
    group = ser.loc['group']
    viral = ser.loc['vir']
    cellular = sum(ser.loc[['arc', 'bac', 'euk']])
    hallmark = ser.loc['hallmark_cnt']
    score = ser.loc['trim_pr']
    d_desc['shape'] = shape
    d_desc['start'] = trim_start_bp
    d_desc['end'] = trim_end_bp
    d_desc['start_ind'] = trim_start_ind
    d_desc['end_ind'] = trim_end_ind
    d_desc['viral'] = viral
    d_desc['cellular'] = cellular
    d_desc['group'] = group
    d_desc['score'] = score
    d_desc['hallmark'] = hallmark
    return d_desc
CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])

def main(seqfile, full_f, part_f, full_seq, part_seq, full_out, part_out, seqname_suffix_off):
    """Extract substring sequences based in boundries

        \x08
        <SEQFILE>: contig file
        <FULL-F>: full seq boudary info
        <PART-F>: partial seq boudary info
        <FULL-SEQ>: full seq trimmed according to boudary
        <PART-SEQ>: partial seq extracted according to boudary
        <FULL-OUT>: new full seq bourdary info
        <PART-OUT>: new partial seq bourdary info

    """
    lytic_f = full_seq
    lyso_f = part_seq
    df_full = pd.read_csv(full_f, header=0, sep='\t', index_col='seqname')
    df_full.index = df_full.index.astype('str')
    df_part = pd.read_csv(part_f, header=0, sep='\t', index_col='seqname')
    df_part.index = df_part.index.astype('str')
    df_full['shape'] = 'NA'
    df_part['shape'] = 'NA'
    df_full['seqname_new'] = 'NA'
    df_part['seqname_new'] = 'NA'
    with screed.open(seqfile) as sp, open(lytic_f, 'w') as fw_lytic, open(lyso_f, 'w') as fw_lyso:
        st_full = set(df_full.index)
        st_part = set(df_part.index)
        for rec in sp:
            lis = rec.name.split(None, 1)
            seqname = lis[0]
            try:
                shape = lis[1]
            except IndexError as e:
                mes = '{} in {} does not have shape (linear or circular) info'
                logging.error(mes.format(seqname, seqfile))
                shape = 'NA'
            seqname = seqname.rsplit('||', 1)[0]
            if seqname in st_full:
                ser = df_full.loc[seqname, :]
                df_full.loc[seqname, 'shape'] = shape
                full_start_ind = ser.loc['full_orf_index_start']
                full_end_ind = ser.loc['full_orf_index_end']
                full_start_bp = ser.loc['full_bp_start']
                full_end_bp = ser.loc['full_bp_end']
                d_desc = get_fasta_desc_d(ser, shape)
                trim_start_bp = d_desc['start']
                trim_end_bp = d_desc['end']
                trim_start_ind = d_desc['start_ind']
                trim_end_ind = d_desc['end_ind']
                desc = FASTA_DESC_FORMAT_TEMPLATE.format(**d_desc)
                if shape == 'circular':
                    trim_start_bp_adj = trim_start_bp - full_start_bp + 1
                    trim_end_bp_adj = trim_end_bp - full_start_bp + 1
                else:
                    trim_start_bp_adj = trim_start_bp
                    trim_end_bp_adj = trim_end_bp
                if trim_start_ind == full_start_ind and trim_end_ind == full_end_ind:
                    seq = rec.sequence[trim_start_bp_adj - 1:trim_end_bp]
                else:
                    seq = rec.sequence[trim_start_bp_adj - 1:trim_end_bp]
                if seqname_suffix_off:
                    df_full.loc[seqname, 'seqname_new'] = f'{seqname}'
                    mes = f'>{seqname}  {desc}\n{seq}\n'
                else:
                    df_full.loc[seqname, 'seqname_new'] = f'{seqname}||full'
                    mes = f'>{seqname}||full  {desc}\n{seq}\n'
                fw_lytic.write(mes)
            elif seqname in st_part:
                _df = df_part.loc[df_part.index == seqname, :]
                for i in range(len(_df)):
                    ser = _df.iloc[i, :]
                    d_desc = get_fasta_desc_d(ser, shape)
                    trim_start_bp = d_desc['start']
                    trim_end_bp = d_desc['end']
                    trim_start_ind = d_desc['start_ind']
                    trim_end_ind = d_desc['end_ind']
                    desc = FASTA_DESC_FORMAT_TEMPLATE.format(**d_desc)
                    seq = rec.sequence[trim_start_bp - 1:trim_end_bp]
                    sel = (df_part.index == seqname) & (df_part['trim_orf_index_start'] == trim_start_ind)
                    df_part.loc[sel, 'shape'] = shape
                    if seqname_suffix_off:
                        mes = f'>{seqname}  {desc}\n{seq}\n'
                        seqname_new = f'{seqname}'
                    else:
                        mes = f'>{seqname}||{i}_partial  {desc}\n{seq}\n'
                        seqname_new = f'{seqname}||{i}_partial'
                    df_part.loc[sel, 'seqname_new'] = seqname_new
                    fw_lyso.write(mes)
    df_full.to_csv(full_out, sep='\t', na_rep='nan', index_label='seqname')
    df_part.to_csv(part_out, sep='\t', na_rep='nan', index_label='seqname')
