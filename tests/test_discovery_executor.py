import threading

import pytest

from ViOTUcluster.discovery_executor import Task, allocate_cpus, execute


@pytest.mark.parametrize('weight,expected', [(4, {'genomad': 5, 'hmm': 19}),
                                            (7, {'genomad': 3, 'hmm': 21})])
def test_long_hmm_search_gets_more_cpu_without_oversubscribing(weight, expected):
    barrier = threading.Barrier(2)
    def work(cpus):
        barrier.wait(timeout=5)
        return cpus
    result, _ = execute([Task('genomad', work, cpus=24),
                         Task('hmm', work, cpus=24, weight=weight)], 24)
    assert result == expected


def test_fractional_shares_are_rounded_jointly_instead_of_starving_the_first_task():
    barrier = threading.Barrier(2)
    def work(cpus):
        barrier.wait(timeout=5)
        return cpus
    result, _ = execute([Task('genomad', work, cpus=12),
                         Task('hmm', work, cpus=12, weight=7)], 12)
    assert result == {'genomad': 2, 'hmm': 10}


@pytest.mark.parametrize('threads', [2, 3, 4, 8, 12, 16, 24, 32, 64])
def test_elastic_search_receives_released_cpus_for_any_total_budget(threads):
    started, grew = threading.Event(), threading.Event()
    limits = []
    def resize(cpus):
        limits.append(cpus)
        if cpus == threads:
            grew.set()
    def fixed(cpus):
        assert started.wait(5)
        return cpus
    def elastic(cpus):
        started.set()
        assert grew.wait(5), 'HMM kept its startup CPU allocation'
        return cpus
    result, records = execute([Task('genomad', fixed, cpus=threads),
        Task('hmm', elastic, cpus=threads, elastic=True, on_resize=resize)], threads)
    assert result['genomad'] + result['hmm'] == threads
    assert abs(result['genomad'] - result['hmm']) <= 1
    assert limits == [result['hmm'], threads]
    record = next(r for r in records if r['task'] == 'hmm')
    assert [r['cpus'] for r in record['cpu_allocations']] == limits


def test_pending_static_work_is_admitted_before_elastic_growth():
    first_done, second_started, finish = threading.Event(), threading.Event(), threading.Event()
    limits = []
    def first(cpus):
        assert first_done.wait(5)
    def second(cpus):
        second_started.set()
        return cpus
    def resize(cpus):
        limits.append(cpus)
        if cpus == 8:
            finish.set()
    def elastic(cpus):
        first_done.set()
        assert second_started.wait(5), 'Elastic growth blocked the next ready task'
        assert finish.wait(5)
    _, records = execute([Task('first', first, cpus=8),
        Task('hmm', elastic, cpus=8, elastic=True, on_resize=resize),
        Task('second', second, ('first',), cpus=8)], 8)
    second_record = next(r for r in records if r['task'] == 'second')
    assert second_record['cpus'] == 4
    assert limits == [4, 8]


def test_two_elastic_samples_share_released_cpus_without_exceeding_the_global_budget():
    barrier = threading.Barrier(3)
    a_grew, b_grew, b_full = threading.Event(), threading.Event(), threading.Event()
    def resize_a(cpus):
        if cpus == 6:
            a_grew.set()
    def resize_b(cpus):
        if cpus == 6:
            b_grew.set()
        if cpus == 12:
            b_full.set()
    def fixed(cpus):
        barrier.wait(timeout=5)
    def first(cpus):
        barrier.wait(timeout=5)
        assert a_grew.wait(5) and b_grew.wait(5)
    def second(cpus):
        barrier.wait(timeout=5)
        assert b_full.wait(5)
    _, records = execute([Task('fixed', fixed, cpus=12),
        Task('a', first, cpus=12, elastic=True, on_resize=resize_a),
        Task('b', second, cpus=12, elastic=True, on_resize=resize_b)], 12, max_cpu_jobs=3)
    events = []
    for record in records:
        events.extend((a['seconds'], record['task'], a['cpus']) for a in record['cpu_allocations'])
        events.append((record['finished_seconds'], record['task'], 0))
    allocations = {}
    for _, name, cpus in sorted(events, key=lambda r: (r[0], r[2] != 0)):
        allocations[name] = cpus
        assert sum(allocations.values()) <= 12


def test_integer_allocation_respects_bounds_across_small_and_large_budgets():
    for budget in range(1, 65):
        tasks = [Task('a', None, cpus=budget), Task('b', None, cpus=max(1, budget // 3), weight=7),
                 Task('c', None, cpus=budget, weight=2)][:min(budget, 3)]
        result = allocate_cpus(tasks, budget)
        assert sum(result.values()) == budget
        assert all(1 <= result[task.name] <= task.cpus for task in tasks)


def test_one_thread_runs_the_static_and_elastic_tasks_serially():
    limits = []
    result, records = execute([Task('fixed', lambda cpus: cpus),
        Task('hmm', lambda cpus: cpus, elastic=True, on_resize=limits.append)], 1)
    assert result == {'fixed': 1, 'hmm': 1} and limits == [1]
    assert records[1]['started_seconds'] >= records[0]['finished_seconds']


def test_independent_cpu_tasks_run_together_within_the_requested_thread_budget():
    barrier = threading.Barrier(2)
    lock = threading.Lock()
    active = [0]
    peak = [0]
    def work(cpus):
        with lock:
            active[0] += cpus
            peak[0] = max(peak[0], active[0])
        barrier.wait(timeout=5)
        with lock:
            active[0] -= cpus
        return cpus
    result, records = execute([Task("genomad", work, cpus=8), Task("hmm", work, cpus=8)], 8)
    assert result == {"genomad": 4, "hmm": 4}
    assert peak[0] == 8 and all(row["status"] == "completed" for row in records)


def test_checkv_starts_after_its_sample_callers_while_other_samples_run():
    started, merged = threading.Event(), threading.Event()
    def other(cpus):
        started.set()
        assert merged.wait(5), "CheckV waited for another sample"
    def first(cpus):
        assert started.wait(5)
    def checkv(cpus):
        merged.set()
    tasks = [Task("other", other), Task("first", first),
             Task("CheckV", checkv, ("first",))]
    results, _ = execute(tasks, 3)
    assert set(results) == {"other", "first", "CheckV"}


def test_a_failed_branch_cancels_siblings_and_never_executes_fusion():
    stop, sibling = threading.Event(), threading.Event()
    class Commands:
        def cancel(self):
            stop.set()
    def waiting(cpus):
        sibling.set()
        assert stop.wait(5)
    def failed(cpus):
        assert sibling.wait(5)
        raise RuntimeError("failed native tool")
    def forbidden(cpus):
        pytest.fail("Fusion ran after a branch failed")
    with pytest.raises(RuntimeError, match="failed native"):
        execute([Task("waiting", waiting), Task("failed", failed),
                 Task("merge", forbidden, ("waiting", "failed"))], 2, commands=Commands())


def test_unknown_and_cyclic_dependencies_fail_instead_of_waiting_forever():
    with pytest.raises(ValueError, match="unknown"):
        execute([Task("A", lambda cpus: None, ("missing",))], 1)
    with pytest.raises(ValueError, match="Unresolved"):
        execute([Task("A", lambda cpus: None, ("B",)), Task("B", lambda cpus: None, ("A",))], 1)
