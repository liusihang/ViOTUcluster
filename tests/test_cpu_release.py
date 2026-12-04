import ast
from pathlib import Path

import pytest

from ViOTUcluster import discovery, downstream, viotucluster_cli, viotucluster_allinone_cli
from ViOTUcluster.pipeline import ViOTUclusterPipeline


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('available,requested,effective', [(4, 8, 4), (16, 8, 8), (4, 0, 4)])
def test_requested_threads_are_bounded_by_the_available_cpus(monkeypatch, available, requested, effective):
    from ViOTUcluster import config
    monkeypatch.setattr(config.multiprocessing, 'cpu_count', lambda: available)
    assert config.get_threads(requested) == effective


def test_main_pipeline_uses_optimized_discovery_and_cpu_downstream_by_default(tmp_path, monkeypatch):
    pipeline = ViOTUclusterPipeline(str(tmp_path), str(tmp_path), str(tmp_path / 'job'), str(tmp_path),
                                   threads=2, disable_binning=True)
    for method in ('validate_inputs', 'setup_directories', 'run_filter_contigs'):
        monkeypatch.setattr(pipeline, method, lambda: True)
    calls = []
    monkeypatch.setattr(discovery, 'launch_discovery', lambda *a, **k: calls.append(('discovery', a, k)))
    monkeypatch.setattr(downstream, 'launch_downstream', lambda *a, **k: calls.append(('downstream', a, k)))
    monkeypatch.setattr(pipeline, '_run_module', lambda *a: pytest.fail('Default pipeline invoked a legacy workflow'))
    assert pipeline.run() == 0
    assert [item[0] for item in calls] == ['discovery', 'downstream']
    assert calls[0][1][0] is None and calls[1][1][0] is None
    assert calls[1][2]['disable_binning'] is True


def test_failed_discovery_stops_before_downstream(tmp_path, monkeypatch):
    pipeline = ViOTUclusterPipeline(str(tmp_path), str(tmp_path), str(tmp_path / 'job'), str(tmp_path), threads=2)
    for method in ('validate_inputs', 'setup_directories', 'run_filter_contigs'):
        monkeypatch.setattr(pipeline, method, lambda: True)
    def failed(*args, **kwargs):
        raise RuntimeError('caller failed')
    monkeypatch.setattr(discovery, 'launch_discovery', failed)
    monkeypatch.setattr(downstream, 'launch_downstream', lambda *a, **k: pytest.fail('Downstream ran after failed discovery'))
    assert pipeline.run() == 1


@pytest.mark.parametrize('module', [viotucluster_cli, viotucluster_allinone_cli])
def test_main_cli_exposes_only_cpu_configuration(module):
    options = {option for action in module.create_parser()._actions for option in action.option_strings}
    assert '--discovery-config' in options
    assert '--capsid-config' not in options and '--hallmark-config' not in options


def test_package_has_no_model_modules_or_dependency_declarations():
    package = ROOT / 'ViOTUcluster'
    assert not list(package.glob('capsid*.py'))
    assert not (package / 'hallmark.py').exists()
    assert not (package / 'screen_exchange.py').exists()
    tree = ast.parse((ROOT / 'setup.py').read_text())
    setup = next(node for node in ast.walk(tree) if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'setup')
    requires = ast.literal_eval(next(keyword.value for keyword in setup.keywords if keyword.arg == 'install_requires'))
    assert {'pyhmmer==0.10.14', 'pyrodigal-gv==0.3.2', 'pyrodigal==3.6.3'} <= set(requires)
    assert not any(name in (ROOT / 'setup.py').read_text().lower() for name in ('esmcapsid', 'torch', 'transformers', 'peft'))


def test_downstream_catalog_stops_in_an_ordinary_cpu_state(tmp_path, monkeypatch):
    from ViOTUcluster import downstream_catalog
    from ViOTUcluster import downstream_cpu
    monkeypatch.setattr(downstream_catalog, 'build_catalog', lambda *a: {'catalog_id': 'control'})
    monkeypatch.setattr(downstream_cpu, 'cpu_tasks', lambda *a: pytest.fail('catalog ran profiling'))
    value = downstream.run_downstream(tmp_path, None, None, stage='catalog', disable_binning=True)
    assert value == {'status': 'completed', 'stage': 'catalog', 'catalog_id': 'control'}
    import json
    assert json.loads((tmp_path / 'Downstream/run.json').read_text())['status'] == 'awaiting_cpu'
    assert not (tmp_path / 'CapsidInput').exists()
