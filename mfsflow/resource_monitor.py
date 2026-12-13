"""Best-effort Linux process-tree sampling for one timed section."""

import os
import threading
from contextlib import contextmanager
from pathlib import Path


def _disk_bytes():
    # Linux includes waited-for children in /proc/self/io.
    try:
        counters = dict(line.split(":", 1) for line in Path("/proc/self/io").read_text().splitlines())
        return int(counters["read_bytes"]), int(counters["write_bytes"])
    except (OSError, ValueError, KeyError):
        return None


def _rss_kib():
    todo = [os.getpid()]
    seen = set()
    total = 0
    while todo:
        pid = todo.pop()
        if pid in seen:
            continue
        seen.add(pid)
        root = Path("/proc") / str(pid)
        try:
            for line in (root / "status").read_text(errors="replace").splitlines():
                if line.startswith("VmRSS:"):
                    total += int(line.split()[1])
                    break
            for task in (root / "task").iterdir():
                try:
                    todo.extend(map(int, (task / "children").read_text().split()))
                except (OSError, ValueError):
                    continue
        except (OSError, ValueError, IndexError):
            continue
    return total


_lock = threading.Lock()
_peaks = {}
_worker = None


def _sample_locked():
    rss = _rss_kib()
    for token in _peaks:
        _peaks[token] = max(_peaks[token], rss)


def _monitor(stop):
    while not stop.wait(0.5):
        with _lock:
            if not stop.is_set():
                _sample_locked()


@contextmanager
def sample_resources():
    """Share one periodic process-tree scan across overlapping time windows."""
    global _worker
    fields = []
    if not Path("/proc/self/status").exists():
        yield fields
        return
    token = object()
    with _lock:
        _peaks[token] = 0
        _sample_locked()
        if _worker is None:
            stop = threading.Event()
            thread = threading.Thread(target=_monitor, args=(stop,), daemon=True)
            try:
                thread.start()
            except RuntimeError:
                pass  # Still collect boundary samples when threads are exhausted.
            else:
                _worker = (stop, thread)
    before = _disk_bytes()
    try:
        yield fields
    finally:
        after = _disk_bytes()
        closing = None
        with _lock:
            _sample_locked()
            peak = _peaks.pop(token)
            if not _peaks and _worker is not None:
                stop, closing = _worker
                _worker = None
                stop.set()
        if closing is not None:
            closing.join()
        if peak:
            fields.append(f"stage_tree_rss_mb={peak / 1024:.1f}")
        if before and after:
            for label, start, end in zip(("read_bytes", "write_bytes"), before, after):
                fields.append(f"{label}={max(0, end - start)}")
