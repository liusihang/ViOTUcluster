import json

import pytest

from ViOTUcluster import discovery
from test_capsid import config_fixture


def test_prepare_check_does_not_require_a_database_or_s_model(monkeypatch, capsys):
    monkeypatch.setattr(discovery, 'predictor_namespace', lambda: {'predictor': 'fixture'})
    def forbidden(*args, **kwargs):
        pytest.fail('Prepare checked a CPU database or S model')
    monkeypatch.setattr(discovery, 'preflight', forbidden)
    discovery.main(['--stage', 'prepare', '--check'])
    assert json.loads(capsys.readouterr().out)['stage'] == 'prepare'


def test_screen_check_does_not_preflight_cpu_tools(tmp_path, monkeypatch, capsys):
    config = config_fixture(tmp_path)
    def forbidden(*args, **kwargs):
        pytest.fail('Screen checked the CPU tools')
    monkeypatch.setattr(discovery, 'preflight', forbidden)
    discovery.main(['--stage', 'screen', '--check', '--hallmark-config', str(config)])
    assert json.loads(capsys.readouterr().out)['stage'] == 'screen'


def test_all_requires_s_configuration_before_generating_proteins(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('All prepared proteins before validating its required configuration')
    monkeypatch.setattr(discovery, 'prepare_stage', forbidden)
    with pytest.raises(SystemExit) as exc:
        discovery.main(['--input', 'contigs', '--output', 'result'])
    assert exc.value.code == 2
