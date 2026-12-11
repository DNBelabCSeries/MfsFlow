"""Manage subprocesses that own a dedicated process group."""

import os
import signal
import subprocess
import threading
import time
from contextlib import contextmanager


PROCESS_GROUP_OPTIONS = {"start_new_session": True} if os.name == "posix" else {}


@contextmanager
def cancel_on_sigterm():
    """Unwind the pipeline on a scheduler termination signal."""
    if threading.current_thread() is not threading.main_thread():
        yield
        return

    cancelled = False

    def cancel(signum, _frame):
        nonlocal cancelled
        if not cancelled:
            cancelled = True
            raise SystemExit(128 + signum)

    previous = signal.signal(signal.SIGTERM, cancel)
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)


def _signal_group(process, sig):
    try:
        if PROCESS_GROUP_OPTIONS:
            # Descendants can still be alive after the group leader exits.
            os.killpg(process.pid, sig)
        elif process.poll() is None:
            (process.terminate if sig == signal.SIGTERM else process.kill)()
    except ProcessLookupError:
        pass


def terminate_process_groups(processes, *, grace=2):
    """Signal every group first, then reap its leader within a shared deadline."""
    for process in processes:
        _signal_group(process, signal.SIGTERM)

    deadline = time.monotonic() + grace
    for process in processes:
        try:
            process.wait(timeout=max(0, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            break

    # A descendant can ignore SIGTERM even if its leader already exited.
    for process in processes:
        _signal_group(process, signal.SIGKILL)
    deadline = time.monotonic() + grace
    for process in processes:
        try:
            process.wait(timeout=max(0, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            continue
