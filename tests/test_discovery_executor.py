import threading

import pytest

from ViOTUcluster.discovery_executor import Task, execute


@pytest.mark.parametrize('weight,expected', [(4, {'genomad': 4, 'hmm': 20}),
                                            (7, {'genomad': 3, 'hmm': 21})])
def test_long_hmm_search_gets_more_cpu_without_oversubscribing(weight, expected):
    barrier = threading.Barrier(2)
    def work(cpus):
        barrier.wait(timeout=5)
        return cpus
    result, _ = execute([Task('genomad', work, cpus=24),
                         Task('hmm', work, cpus=24, weight=weight)], 24)
    assert result == expected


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
