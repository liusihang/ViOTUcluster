from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

from ViOTUcluster.CrossValid import select_contigs
from ViOTUcluster.check_removal import filter_sequences


def caller_fixture(root):
    names = ['gn_only', 'vs_only', 'vv_only', 'plasmid', 'chromosome', 'ordinary']
    gn, vv, vs, output = [root / name for name in ('gn', 'vv', 'vs', 'output')]
    for path in (gn, vv, vs, output):
        path.mkdir()
    pd.DataFrame({'seq_name': names, 'virus_score': [.95, .1, .1, .95, .95, .1],
                  'n_hallmarks': [1] * 6, 'fdr': [.01] * 6}).to_csv(gn / 'sample_virus_summary.tsv', sep='\t', index=False)
    pd.DataFrame({'seq_name': ['plasmid']}).to_csv(gn / 'sample_plasmid_summary.tsv', sep='\t', index=False)
    pd.DataFrame({'Contig': names, 'Prediction': ['Uncertain', 'Uncertain', 'Virus', 'Plasmid', 'Chromosome', 'Uncertain']}).to_csv(
        vv / 'sample_result_table.csv', index=False)
    pd.DataFrame({'seq_name': names, 'max_score': [.1, .98, .1, .1, .1, .1], 'hallmark': [1] * 6,
                  'max_score_group': ['dsDNAphage'] * 6}).to_csv(vs / 'final-viral-score.tsv', sep='\t', index=False)
    return names, gn, vv, vs, output


@pytest.mark.parametrize('mode', ['concentration', 'non-concentration'])
def test_all_three_callers_contribute_before_nonviral_exclusion(tmp_path, mode):
    names, gn, vv, vs, output = caller_fixture(tmp_path)
    selected = select_contigs(gn, vv, vs, 'sample', output, mode, contig_ids=set(names))
    expected = {'gn_only', 'vs_only', 'vv_only'}
    if mode == 'concentration':
        expected.add('chromosome')
    assert selected == expected
    evidence = pd.read_csv(output / 'sample_viral_evidence.tsv', sep='\t').set_index('contig_id')
    assert set(evidence.index) == set(names)
    assert evidence.loc['plasmid', 'decision'] == 'excluded_plasmid'
    assert evidence.loc['ordinary', 'decision'] == 'not_selected'


def test_genomad_provirus_maps_back_to_its_source_contig(tmp_path):
    names, gn, vv, vs, output = caller_fixture(tmp_path)
    path = gn / 'sample_virus_summary.tsv'
    frame = pd.read_csv(path, sep='\t')
    frame.loc[0, 'seq_name'] = 'gn_only|provirus_10_2000'
    frame.to_csv(path, sep='\t', index=False)
    selected = select_contigs(gn, vv, vs, 'sample', output, 'non-concentration', contig_ids=set(names))
    assert 'gn_only' in selected and 'gn_only|provirus_10_2000' not in selected


def test_checkv_removes_host_only_or_host_provirus_without_viral_genes(tmp_path):
    fasta = tmp_path / 'selected.fasta'
    names = ['viral', 'host_only', 'provirus_only', 'unknown']
    fasta.write_text(''.join('>{}\nATGC\n'.format(name) for name in names))
    quality = tmp_path / 'quality.tsv'
    pd.DataFrame({'contig_id': names, 'viral_genes': [1, 0, 0, 0], 'host_genes': [2, 2, 0, 0],
                  'provirus': ['No', 'No', 'Yes', 'No']}).to_csv(quality, sep='\t', index=False)
    filter_sequences(quality, str(fasta))
    assert {record.id for record in SeqIO.parse(fasta, 'fasta')} == {'viral', 'unknown'}
