import json
import multiprocessing
import os
import socket
import tempfile
import unittest

from mfsflow.run_lock import OutputRunLock


def _contend(outdir, start, finish, results):
    start.wait()
    try:
        with OutputRunLock(outdir):
            results.put("acquired")
            finish.wait(10)
    except RuntimeError as exc:
        results.put(str(exc))


class OutputRunLockTests(unittest.TestCase):
    def test_lock_lifecycle(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            lock_path = os.path.join(tmpdir, ".run.lock")
            with OutputRunLock(tmpdir):
                self.assertTrue(os.path.isfile(lock_path))
                with self.assertRaisesRegex(RuntimeError, "already being processed"):
                    OutputRunLock(tmpdir).acquire()
            self.assertFalse(os.path.exists(lock_path))

    def test_two_processes_recover_one_stale_lock(self):
        ctx = multiprocessing.get_context("spawn")
        with tempfile.TemporaryDirectory() as directory:
            with open(os.path.join(directory, ".run.lock"), "w") as handle:
                json.dump({"pid": 999999999, "host": socket.gethostname()}, handle)
            start, finish, results = ctx.Barrier(2), ctx.Event(), ctx.Queue()
            workers = [ctx.Process(target=_contend, args=(directory, start, finish, results)) for _ in range(2)]
            for worker in workers:
                worker.start()
            try:
                outcomes = [results.get(timeout=10) for _ in workers]
                self.assertEqual(outcomes.count("acquired"), 1)
                self.assertTrue(any("already being processed" in value for value in outcomes))
            finally:
                finish.set()
                for worker in workers:
                    worker.join(10)
            self.assertEqual([w.exitcode for w in workers], [0, 0])

    def test_malformed_lock_is_not_removed_automatically(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            lock_path = os.path.join(tmpdir, ".run.lock")
            with open(lock_path, "w", encoding="utf-8") as handle:
                handle.write("incomplete")

            with self.assertRaisesRegex(RuntimeError, "unknown process"):
                OutputRunLock(tmpdir).acquire()
            self.assertTrue(os.path.exists(lock_path))

    def test_stale_same_host_lock_can_be_replaced(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            lock_path = os.path.join(tmpdir, ".run.lock")
            with open(lock_path, "w", encoding="utf-8") as handle:
                json.dump({"pid": 999999999, "host": socket.gethostname()}, handle)

            lock = OutputRunLock(tmpdir)
            lock.acquire()
            try:
                with open(lock_path, "r", encoding="utf-8") as handle:
                    owner = json.load(handle)
                self.assertEqual(owner["pid"], os.getpid())
            finally:
                lock.release()


if __name__ == "__main__":
    unittest.main()
