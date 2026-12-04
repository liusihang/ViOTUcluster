"""Preserve CheckV's tblout parser contract while sharing in-memory targets."""
import subprocess
import shutil

import pytest

pyhmmer = pytest.importorskip('pyhmmer')
checkv = pytest.importorskip('checkv')
from checkv.utility import parse_hmmsearch


PROTEIN = 'MKKLAVLVASLAVATATATASQADKTFGQLVTADQLAAGADAVVVSTSKVGGGQIVSTKLDNAGQVTITKVDGKDTVTVE'


def test_checkv_search_matches_external_tblout_and_preserves_target_multiset(tmp_path):
    from ViOTUcluster.checkv_hmm import search_hmms
    executable = shutil.which('hmmsearch')
    if executable is None:
        pytest.skip('HMMER executable required for independent comparison')
    alphabet = pyhmmer.easel.Alphabet.amino()
    sequence = pyhmmer.easel.TextSequence(name=b'model', sequence=PROTEIN).digitize(alphabet)
    hmm = pyhmmer.plan7.Builder(alphabet, seed=42).build(sequence, pyhmmer.plan7.Background(alphabet))[0]
    hmm.accession = b'TEST.1'
    database = tmp_path / 'database'
    database.mkdir()
    with (database / '1.hmm').open('wb') as handle:
        hmm.write(handle)
    targets = tmp_path / 'proteins.faa'
    targets.write_text('>one_1\n' + PROTEIN + '\n>two_1\n' + PROTEIN + '\n')
    reference = tmp_path / 'reference.tbl'
    subprocess.run([executable, '--noali', '-o', '/dev/null', '-E', '10', '--tblout', str(reference),
                    '--cpu', '0', str(database / '1.hmm'), str(targets)], check=True)
    expected = list(parse_hmmsearch(reference))
    result = search_hmms(tmp_path, 2, database)
    assert list(parse_hmmsearch(tmp_path / 'hmmsearch.txt')) == expected
    assert {row['qname'] for row in expected} == {'one_1', 'two_1'}
    assert result['target_orfs'] == 2
    assert result['models'] == 1
    assert result['target_deduplication'] is False
    assert result['options'] == {'E': 10.0, 'seed': 42}


def test_equal_score_models_follow_filename_order_not_creation_order(tmp_path):
    from ViOTUcluster.checkv_hmm import search_hmms
    alphabet = pyhmmer.easel.Alphabet.amino()
    sequence = pyhmmer.easel.TextSequence(name=b'model', sequence=PROTEIN).digitize(alphabet)
    hmm = pyhmmer.plan7.Builder(alphabet, seed=42).build(sequence, pyhmmer.plan7.Background(alphabet))[0]
    database = tmp_path / 'database'
    database.mkdir()
    for name in ('2', '1'):
        hmm.name = ('model_' + name).encode()
        with (database / (name + '.hmm')).open('wb') as handle:
            hmm.write(handle)
    (tmp_path / 'proteins.faa').write_text('>one_1\n' + PROTEIN + '\n')
    result = search_hmms(tmp_path, 2, database)
    rows = list(parse_hmmsearch(tmp_path / 'hmmsearch.txt'))
    assert result['query_files'] == ['1.hmm', '2.hmm']
    assert [row['tname'] for row in rows] == ['model_1', 'model_2']
    assert rows[0]['score'] == rows[1]['score']


def test_empty_checkv_targets_produce_a_valid_empty_table(tmp_path):
    from ViOTUcluster.checkv_hmm import search_hmms
    database = tmp_path / 'database'
    database.mkdir()
    # An empty input must not be parsed as a malformed FASTA or handed to HMMER.
    (tmp_path / 'proteins.faa').write_text('')
    result = search_hmms(tmp_path, 1, database)
    assert result['target_orfs'] == 0
    assert list(parse_hmmsearch(tmp_path / 'hmmsearch.txt')) == []


@pytest.mark.parametrize('fail', [False, True])
def test_native_checkv_restores_search_hook_on_success_and_failure(tmp_path, monkeypatch, fail):
    from ViOTUcluster import native_inputs
    from ViOTUcluster.checkv_hmm import search_hmms
    original = checkv.utility.search_hmms
    calls = []

    def subset(bundle, fasta, proteins):
        proteins.write_text('>one_1\n' + PROTEIN + '\n')

    def contamination(options):
        assert checkv.utility.search_hmms is search_hmms
        calls.append('contamination')
        if fail:
            raise RuntimeError('HMM search failed')

    monkeypatch.setattr(native_inputs, 'subset_proteins', subset)
    monkeypatch.setattr(checkv.contamination, 'main', contamination)
    for name in ('completeness', 'complete_genomes', 'quality_summary'):
        monkeypatch.setattr(getattr(checkv, name), 'main', lambda options, name=name: calls.append(name))
    fasta = tmp_path / 'input.fna'
    fasta.write_text('>one\nATGC\n')
    argv = ['end_to_end', str(fasta), str(tmp_path / 'output')]
    if fail:
        with pytest.raises(RuntimeError, match='HMM search failed'):
            native_inputs.run_checkv(tmp_path, argv)
        assert calls == ['contamination']
    else:
        native_inputs.run_checkv(tmp_path, argv)
        assert calls == ['contamination', 'completeness', 'complete_genomes', 'quality_summary']
    assert checkv.utility.search_hmms is original
