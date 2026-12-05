"""Bounded task execution for this pipeline's CPU dependency graph."""
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import dataclass, replace
from fractions import Fraction
import os
from pathlib import Path
import signal
import subprocess
import threading
import time


@dataclass
class Task:
    name: str
    action: object
    dependencies: tuple = ()
    cpus: int = 1
    weight: int = 1
    elastic: bool = False
    on_resize: object = None


def allocate_cpus(tasks, budget, minimum=None):
    """Distribute whole CPUs jointly, respecting per-task bounds and weights."""
    minimum = minimum or {}
    allocations = {task.name: minimum.get(task.name, 1) for task in tasks}
    if sum(allocations.values()) > budget:
        raise ValueError('CPU budget is smaller than the required task minima')
    for _ in range(budget - sum(allocations.values())):
        eligible = [task for task in tasks if allocations[task.name] < task.cpus]
        if not eligible:
            break
        task = min(eligible, key=lambda task: Fraction(allocations[task.name], task.weight))
        allocations[task.name] += 1
    return allocations


class Commands:
    """Own subprocess groups so a failed branch can stop its sibling commands."""
    def __init__(self):
        self._lock = threading.Lock()
        self._processes = set()
        self._cancelled = False

    def run(self, command, log, env):
        Path(log).parent.mkdir(parents=True, exist_ok=True)
        with Path(log).open("w") as handle:
            with self._lock:
                if self._cancelled:
                    raise RuntimeError("Discovery command cancelled")
                process = subprocess.Popen(command, stdout=handle, stderr=subprocess.STDOUT,
                                           env=env, start_new_session=True)
                self._processes.add(process)
            try:
                code = process.wait()
                if code:
                    raise subprocess.CalledProcessError(code, command)
            finally:
                with self._lock:
                    self._processes.discard(process)

    def cancel(self):
        with self._lock:
            self._cancelled = True
            processes = list(self._processes)
        for process in processes:
            if process.poll() is None:
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
        deadline = time.monotonic() + 5
        for process in processes:
            try:
                process.wait(timeout=max(.01, deadline - time.monotonic()))
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass

    def pipeline(self, commands, log, env):
        """Run a short stream pipeline and check every process, including producers."""
        Path(log).parent.mkdir(parents=True, exist_ok=True)
        processes, previous = [], None
        with Path(log).open("w") as handle:
            try:
                for index, command in enumerate(commands):
                    with self._lock:
                        if self._cancelled:
                            raise RuntimeError("Pipeline command cancelled")
                        process = subprocess.Popen(command, stdin=previous, stdout=subprocess.PIPE if index < len(commands) - 1 else handle,
                                                   stderr=handle, env=env, start_new_session=True)
                        self._processes.add(process)
                    if previous is not None:
                        previous.close()
                    previous = process.stdout
                    processes.append(process)
                for command, process in reversed(list(zip(commands, processes))):
                    code = process.wait()
                    if code:
                        raise subprocess.CalledProcessError(code, command)
            finally:
                if previous is not None:
                    previous.close()
                for process in processes:
                    if process.poll() is None:
                        try:
                            os.killpg(process.pid, signal.SIGTERM)
                        except ProcessLookupError:
                            pass
                    with self._lock:
                        self._processes.discard(process)
                    try:
                        process.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(process.pid, signal.SIGKILL)
                        process.wait()


def execute(tasks, threads, max_cpu_jobs=2, commands=None, progress=None):
    if threads < 1 or max_cpu_jobs < 1:
        raise ValueError("CPU budgets must be positive")
    tasks = list(tasks)
    names = {task.name for task in tasks}
    if len(names) != len(tasks) or any(set(task.dependencies) - names for task in tasks):
        raise ValueError("Duplicate task or unknown dependency")
    if any(task.cpus < 1 or task.cpus > threads for task in tasks):
        raise ValueError("A task's CPU request exceeds the pipeline budget")
    if any(task.weight < 1 for task in tasks):
        raise ValueError("Task CPU weights must be positive")
    if any(task.elastic and not callable(task.on_resize) for task in tasks):
        raise ValueError('An elastic task requires a CPU resize callback')
    requested = {task.name: task for task in tasks}
    pending, running, results, records = list(tasks), {}, {}, []
    pool = ThreadPoolExecutor(max_workers=max_cpu_jobs)
    began = time.monotonic()
    def perform(task):
        started = time.monotonic()
        value = task.action(task.cpus)
        return value, round(time.monotonic() - started, 3)
    try:
        while pending or running:
            used = sum(task.cpus for task in running.values())
            cpu_jobs = len(running)
            ready = [task for task in pending if set(task.dependencies).issubset(results)]
            slots = min(max_cpu_jobs - cpu_jobs, threads - used, len(ready))
            admitted = ready[:slots]
            allocations = allocate_cpus(admitted, threads - used) if admitted else {}
            for task in admitted:
                pending.remove(task)
                allocation = allocations[task.name]
                task = replace(task, cpus=allocation)
                if task.elastic:
                    task.on_resize(allocation)
                running[pool.submit(perform, task)] = task
                used += task.cpus
                cpu_jobs += 1
                records.append({"task": task.name, "status": "running", "cpus": task.cpus,
                                "cpu_allocations": [{"cpus": task.cpus,
                                    "seconds": round(time.monotonic() - began, 6)}],
                                "started_seconds": round(time.monotonic() - began, 6)})
            # Admit ready work first, then let live HMM model queues consume
            # otherwise idle CPUs. Allocations only grow within a task's life:
            # no CPU is reclaimed while its current model is still computing.
            elastic = [task for task in running.values() if task.elastic]
            if used < threads and elastic:
                minima = {task.name: task.cpus for task in elastic}
                grown = allocate_cpus([requested[task.name] for task in elastic],
                    threads - used + sum(minima.values()), minima)
                for future, task in list(running.items()):
                    if task.elastic and grown[task.name] > task.cpus:
                        allocation = grown[task.name]
                        task.on_resize(allocation)
                        running[future] = replace(task, cpus=allocation)
                        record = next(row for row in records if row['task'] == task.name)
                        record['cpus'] = allocation
                        record['cpu_allocations'].append({'cpus': allocation,
                            'seconds': round(time.monotonic() - began, 6)})
            if progress:
                progress(records)
            if not running:
                if pending:
                    raise ValueError("Unresolved task dependency: " + ", ".join(task.name for task in pending))
                break
            completed, _ = wait(running, timeout=1, return_when=FIRST_COMPLETED)
            for future in completed:
                task = running.pop(future)
                try:
                    value, elapsed = future.result()
                except BaseException as exc:
                    record = next(row for row in records if row["task"] == task.name)
                    record.update(status="failed", error=str(exc), finished_seconds=round(time.monotonic() - began, 6))
                    if progress:
                        progress(records)
                    raise
                results[task.name] = value
                record = next(row for row in records if row["task"] == task.name)
                record.update(status="completed", elapsed_seconds=elapsed,
                              finished_seconds=round(time.monotonic() - began, 6))
        if progress:
            progress(records)
        return results, records
    except BaseException:
        if commands:
            commands.cancel()
        for future in running:
            future.cancel()
        raise
    finally:
        pool.shutdown(wait=True)


def run_logged(command, log, env, timeout=None):
    """Run an isolated stage and recycle its owned descendants on timeout."""
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    with Path(log).open("w") as handle:
        process = subprocess.Popen(command, stdout=handle, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        try:
            code = process.wait(timeout=timeout)
            if code:
                raise subprocess.CalledProcessError(code, command)
        except subprocess.TimeoutExpired:
            from .pipeline import _descendant_pids, _signal_pids, _pid_exists
            descendants = _descendant_pids(process.pid)
            _signal_pids(descendants + [process.pid], signal.SIGTERM)
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                pass
            _signal_pids([pid for pid in descendants + [process.pid] if _pid_exists(pid)], signal.SIGKILL)
            process.wait()
            raise
