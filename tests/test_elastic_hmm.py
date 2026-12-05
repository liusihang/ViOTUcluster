from concurrent.futures import ThreadPoolExecutor
from queue import Queue
import threading

import pytest

from ViOTUcluster.shared_io import write_json


def test_model_queue_expands_live_and_keeps_query_order(tmp_path, monkeypatch):
    from ViOTUcluster import elastic_hmm
    budget = tmp_path / 'budget.json'
    write_json(budget, {'threads': 1})
    started, all_active, release = threading.Event(), threading.Event(), threading.Event()
    later_started = threading.Event()
    lock = threading.Lock()
    active, maximum, cleared = [0], [0], [0]
    targets = object()

    class Pipeline:
        def search_hmm(self, query, received):
            assert received is targets
            with lock:
                active[0] += 1
                maximum[0] = max(maximum[0], active[0])
                started.set()
                if active[0] == 4:
                    all_active.set()
            assert release.wait(5)
            if query == 0:
                assert later_started.wait(5)
            if query >= 8:
                later_started.set()
            with lock:
                active[0] -= 1
            return query
        def clear(self):
            with lock:
                cleared[0] += 1

    monkeypatch.setattr(elastic_hmm, '_pipeline', lambda targets, options: Pipeline())
    search = elastic_hmm.HMMSearch(range(12), targets, threads=4, budget_path=budget)
    with ThreadPoolExecutor(1) as executor:
        result = executor.submit(list, search)
        assert started.wait(5)
        assert maximum[0] == 1
        write_json(budget, {'threads': 4})
        try:
            assert all_active.wait(5), 'The live HMM queue ignored a larger CPU budget'
        finally:
            release.set()
        assert result.result(timeout=5) == list(range(12))
    assert maximum[0] == 4 and cleared[0] == 12
    assert search.stats['peak_active_queries'] == 4
    assert [row['threads'] for row in search.stats['cpu_allocations']] == [1, 4]


def test_failed_query_stops_waiting_workers_and_preserves_the_error(monkeypatch):
    from ViOTUcluster import elastic_hmm
    class Pipeline:
        def search_hmm(self, query, targets):
            if query == 1:
                raise ValueError('invalid native HMM')
            return query
        def clear(self):
            pass
    monkeypatch.setattr(elastic_hmm, '_pipeline', lambda targets, options: Pipeline())
    search = elastic_hmm.HMMSearch(range(100), object(), threads=4)
    with pytest.raises(ValueError, match='invalid native HMM'):
        list(search)
    assert all(not thread.is_alive() for thread in search._workers)


@pytest.mark.parametrize('limit', [0, 5])
def test_invalid_live_budget_fails_before_starting_workers(tmp_path, limit):
    from ViOTUcluster import elastic_hmm
    budget = tmp_path / 'budget.json'
    write_json(budget, {'threads': limit})
    search = elastic_hmm.HMMSearch([], object(), threads=4, budget_path=budget)
    with pytest.raises(ValueError, match='CPU budget'):
        list(search)


def test_broken_budget_during_search_cancels_waiting_queries(tmp_path, monkeypatch):
    from ViOTUcluster import elastic_hmm
    budget = tmp_path / 'budget.json'
    write_json(budget, {'threads': 1})
    started, release = threading.Event(), threading.Event()
    class Pipeline:
        def search_hmm(self, query, targets):
            started.set()
            assert release.wait(5)
            return query
        def clear(self):
            pass
    monkeypatch.setattr(elastic_hmm, '_pipeline', lambda targets, options: Pipeline())
    search = elastic_hmm.HMMSearch(range(20), object(), threads=4, budget_path=budget)
    with ThreadPoolExecutor(1) as executor:
        result = executor.submit(list, search)
        assert started.wait(5)
        write_json(budget, {'threads': 0})
        try:
            assert search._stop.wait(5)
        finally:
            release.set()
        with pytest.raises(ValueError, match='CPU budget'):
            result.result(timeout=5)
    assert all(not worker.is_alive() for worker in search._workers)


def test_workers_leave_models_queued_until_a_cpu_is_available(tmp_path, monkeypatch):
    from ViOTUcluster import elastic_hmm
    budget = tmp_path / 'budget.json'
    write_json(budget, {'threads': 1})
    started, release, four_removed = threading.Event(), threading.Event(), threading.Event()
    removed = [0]
    lock = threading.Lock()
    class TrackedQueue(Queue):
        def get(self, *args, **kwargs):
            item = super().get(*args, **kwargs)
            if item is not None:
                with lock:
                    removed[0] += 1
                    if removed[0] == 4:
                        four_removed.set()
            return item
    class Pipeline:
        def search_hmm(self, query, targets):
            started.set()
            assert release.wait(5)
            return query
        def clear(self):
            pass
    monkeypatch.setattr(elastic_hmm, 'Queue', TrackedQueue)
    monkeypatch.setattr(elastic_hmm, '_pipeline', lambda targets, options: Pipeline())
    search = elastic_hmm.HMMSearch(range(20), object(), threads=4, budget_path=budget)
    with ThreadPoolExecutor(1) as executor:
        result = executor.submit(list, search)
        assert started.wait(5)
        try:
            assert not four_removed.wait(.2), 'Unallocated workers took models out of the ready queue'
            assert removed[0] == 1
        finally:
            release.set()
        assert result.result(timeout=5) == list(range(20))
