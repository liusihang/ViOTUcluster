import json

import pytest

from ViOTUcluster import discovery


def test_prepare_check_does_not_require_databases(monkeypatch, capsys):
    monkeypatch.setattr(discovery, 'predictor_namespace', lambda: {'predictor': 'fixture'})
    monkeypatch.setattr(discovery, 'preflight', lambda *a: pytest.fail('Prepare checked a database'))
    assert discovery.main(['--stage', 'prepare', '--check']) == 0
    assert json.loads(capsys.readouterr().out)['stage'] == 'prepare'


def test_default_discovery_runs_three_tools_through_checkv_without_config(monkeypatch, capsys):
    calls = []
    monkeypatch.setattr(discovery, 'prepare_stage', lambda *a: calls.append(('prepare', a)))
    def run(*args):
        calls.append(('run', args))
        return {'status': 'completed'}
    monkeypatch.setattr(discovery, 'run_cpu_stage', run)
    assert discovery.main(['--input', 'contigs', '--output', 'result', '--database', 'db']) == 0
    assert [name for name, args in calls] == ['prepare', 'run']
    assert calls[1][1][2] is None and calls[1][1][-1] is True
    assert json.loads(capsys.readouterr().out)['status'] == 'completed'


def test_callers_only_and_checkv_merge_are_independent_cpu_stages(monkeypatch):
    calls = []
    monkeypatch.setattr(discovery, 'run_cpu_stage', lambda *a: calls.append(a) or {})
    monkeypatch.setattr(discovery, 'merge_stage', lambda *a: calls.append(a) or {})
    assert discovery.main(['--stage', 'cpu', '--output', 'result', '--database', 'db']) == 0
    assert calls[0][-1] is False
    assert discovery.main(['--stage', 'merge', '--output', 'result', '--database', 'db']) == 0
    assert calls[1][:3] == ('result', 'db', None)


def test_all_check_needs_only_the_three_cpu_databases(monkeypatch):
    calls = []
    monkeypatch.setattr(discovery, 'preflight', lambda config, db, tools: (calls.append(tools) or {}, {}, []))
    assert discovery.main(['--check', '--database', 'db']) == 0
    assert calls == [('genomad', 'virsorter', 'checkv')]


def test_removed_screen_stage_is_rejected():
    with pytest.raises(SystemExit) as error:
        discovery.main(['--stage', 'screen'])
    assert error.value.code == 2


def test_prepare_binds_gene_files_without_creating_model_exchange(tmp_path):
    pytest.importorskip('pyrodigal_gv')
    source = tmp_path / 'sample.fa'
    source.write_text('>background\n' + 'A' * 300 + '\n')
    output = tmp_path / 'result'
    result = discovery.prepare_stage(source, output, min_length=0, threads=1)
    assert result['status'] == 'completed'
    assert discovery._prepared(output)['dataset_id'] == result['dataset_id']
    assert not (output / 'ScreenInput').exists()
    genes = output / 'SharedGenes/sample/genes.tsv'
    genes.write_text(genes.read_text() + '\n')
    with pytest.raises(ValueError, match='gene input was changed'):
        discovery._prepared(output)
