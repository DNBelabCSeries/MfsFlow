"""Runtime settings shared by the fused Counting launcher and its provenance."""

from mfsflow.memory_limits import job_memory_limit_mib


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


def resolve_fused_bam_sort(settings, accelerator_help, environment=None):
    """Resolve the samtools arguments and the sort settings for provenance."""
    threads = settings["threads"]
    sort_threads = settings["bam_sort_threads"]
    if sort_threads is None:
        sort_threads = (
            min(threads // 2, max(0, threads - 2))
            if "ordered_parallel_counting" in accelerator_help else threads
        )
    sort_threads = min(threads, sort_threads)
    result = {"threads": sort_threads, "memory_mb_per_thread": settings["bam_sort_memory_mb"]}
    if result["memory_mb_per_thread"] is not None or "bam_sort_memory_mb" not in accelerator_help:
        return result

    limit, source = job_memory_limit_mib(environment)
    if limit is not None:
        # samtools multiplies -m by max(1, -@) for its sort buffer. Leave
        # half of the job allocation for writeback and memory outside this buffer.
        result.update(
            memory_mb_per_thread=max(1, limit // (2 * max(1, sort_threads))),
            job_memory_limit_mib=limit,
            memory_source=source,
        )
    return result
