"""Ordered HMM queries with a live CPU limit and shared in-memory targets."""
from collections import deque
from concurrent.futures import Future, TimeoutError
import json
from pathlib import Path
from queue import Empty, Full, Queue
import threading
import time


def _pipeline(targets, options):
    from pyhmmer.plan7 import Pipeline
    return Pipeline(alphabet=targets.alphabet, **options)


class HMMSearch:
    """Keep one public PyHMMER Pipeline per worker, clearing it per query.

    A CPU budget may grow while models are running. The parent reserves those
    CPUs before publishing the larger limit; active models never lose CPUs.
    Only model concurrency changes. Every model sees the full target multiset.
    """
    def __init__(self, queries, targets, threads, budget_path=None, **options):
        self.queries, self.targets, self.threads = queries, targets, threads
        self.budget_path = Path(budget_path) if budget_path else None
        self.options = options
        self.stats = {}
        self._workers = []
        self._condition = threading.Condition()
        self._stop = threading.Event()
        self._error = None
        self._active = 0
        self._occupied = 0

    def _read_limit(self):
        limit = json.loads(self.budget_path.read_text())['threads'] if self.budget_path else self.threads
        if not isinstance(limit, int) or not 1 <= limit <= self.threads:
            raise ValueError('HMM CPU budget must be between 1 and the requested maximum')
        return limit

    def _fail(self, error):
        with self._condition:
            if self._error is None:
                self._error = error
            self._stop.set()
            self._condition.notify_all()

    def _monitor(self):
        try:
            while not self._stop.wait(.1):
                limit = self._read_limit()
                with self._condition:
                    if limit < self._limit:
                        raise ValueError('A running HMM CPU budget may only grow')
                    if limit != self._limit:
                        self._limit = limit
                        self.stats['cpu_allocations'].append({'threads': limit,
                            'seconds': round(time.monotonic() - self._started, 6),
                            'active_queries': self._active})
                        self._condition.notify_all()
        except BaseException as error:
            self._fail(error)

    def _acquire(self):
        with self._condition:
            while self._occupied >= self._limit and not self._stop.is_set():
                self._condition.wait()
            if self._stop.is_set():
                return False
            self._occupied += 1
            return True

    def _worker(self):
        pipeline = None
        while not self._stop.is_set():
            if not self._acquire():
                return
            success, computing, future = False, False, None
            try:
                try:
                    chore = self._queue.get(timeout=.1)
                except Empty:
                    continue
                if chore is None:
                    return
                query, future = chore
                if not future.set_running_or_notify_cancel():
                    continue
                with self._condition:
                    self._active += 1
                    computing = True
                    self.stats['peak_active_queries'] = max(self.stats['peak_active_queries'], self._active)
                if pipeline is None:
                    pipeline = _pipeline(self.targets, self.options)
                hits = pipeline.search_hmm(query, self.targets)
                pipeline.clear()
                success = True
                future.set_result(hits)
            except BaseException as error:
                if future is not None:
                    future.set_exception(error)
                self._fail(error)
            finally:
                with self._condition:
                    self._occupied -= 1
                    self._active -= int(computing)
                    self.stats['completed_queries'] += int(success)
                    self._condition.notify_all()

    def _put(self, chore):
        while not self._stop.is_set():
            try:
                self._queue.put(chore, timeout=.1)
                return
            except Full:
                pass
        raise self._error

    def _result(self, future):
        while True:
            if self._error is not None:
                raise self._error
            try:
                return future.result(timeout=.1)
            except TimeoutError:
                pass

    def __iter__(self):
        self._limit = self._read_limit()
        self._started = time.monotonic()
        self.stats = {'maximum_threads': self.threads, 'initial_threads': self._limit,
            'peak_active_queries': 0, 'completed_queries': 0,
            'cpu_allocations': [{'threads': self._limit, 'seconds': 0., 'active_queries': 0}]}
        self._queue = Queue(maxsize=2 * self.threads)
        pending = deque()
        monitor = threading.Thread(target=self._monitor, name='HMM-CPU-budget') if self.budget_path else None
        self._workers = [threading.Thread(target=self._worker, name='HMM-model-' + str(i))
                         for i in range(self.threads)]
        try:
            if monitor:
                monitor.start()
            for worker in self._workers:
                worker.start()
            for query in self.queries:
                chore = (query, Future())
                self._put(chore)
                pending.append(chore)
                if pending[0][1].done():
                    yield self._result(pending.popleft()[1])
            for _ in self._workers:
                self._put(None)
            while pending:
                yield self._result(pending.popleft()[1])
        finally:
            self._stop.set()
            with self._condition:
                self._condition.notify_all()
            while True:
                try:
                    chore = self._queue.get_nowait()
                    if chore is not None:
                        chore[1].cancel()
                except Empty:
                    break
            for worker in self._workers:
                if worker.ident is not None:
                    worker.join()
            if monitor and monitor.ident is not None:
                monitor.join()
