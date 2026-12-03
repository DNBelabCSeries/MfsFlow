"""Runtime settings shared by the fused Counting launcher and its provenance."""


def _optional_positive_int(options, name):
    value = options.get(name)
    if value is None:
        return None
    if not isinstance(value, (int, str)) or not str(value).strip().isdecimal():
        raise ValueError(f"performance_opts.{name} must be a positive integer")
    value = int(value)
    if value < 1:
        raise ValueError(f"performance_opts.{name} must be a positive integer")
    return value


def fused_thread_settings(performance, threads, sorted_bam):
    threads = max(1, int(threads))
    cap = performance.get("max_dge_workers")
    if cap:
        threads = min(threads, max(1, int(cap)))
    return {
        "threads": threads,
        "bam_sort_threads": _optional_positive_int(performance, "bam_sort_threads") if sorted_bam else None,
        "bam_sort_memory_mb": _optional_positive_int(performance, "bam_sort_memory_mb") if sorted_bam else None,
    }
