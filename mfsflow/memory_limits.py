"""Memory limits visible to the current pipeline process."""

import os
import re
from pathlib import Path


def _positive_int(value):
    try:
        number = int(value)
    except (ValueError, TypeError):
        return None
    return number if number > 0 else None


def _cgroup_memory_limit_mib(proc_self):
    try:
        memberships = (proc_self / "cgroup").read_text().splitlines()
        mounts = (proc_self / "mountinfo").read_text().splitlines()
    except OSError:
        return None

    cgroups = {}
    for line in memberships:
        fields = line.split(":", 2)
        if len(fields) != 3:
            continue
        group, controllers, path = fields
        if group == "0" and not controllers:
            cgroups["cgroup2"] = Path(path)
        elif "memory" in controllers.split(","):
            cgroups["cgroup"] = Path(path)

    limits = []
    for line in mounts:
        mount, _, filesystem = line.partition(" - ")
        fields = filesystem.split()
        if len(fields) != 3:
            continue
        fs_type, _, options = fields
        group_path = cgroups.get(fs_type)
        if group_path is None or ".." in group_path.parts:
            continue
        if fs_type == "cgroup" and "memory" not in options.split(","):
            continue

        # mountinfo escapes whitespace and backslashes in paths as octal.
        root, mountpoint = (
            Path(re.sub(r"\\([0-7]{3})", lambda match: chr(int(match[1], 8)), field))
            for field in mount.split()[3:5]
        )
        try:
            relative = group_path.relative_to(root)
        except ValueError:
            continue
        current = mountpoint / relative
        name = "memory.max" if fs_type == "cgroup2" else "memory.limit_in_bytes"
        # A child with no limit can still be constrained by its parent.
        for directory in (current, *current.parents):
            if directory != mountpoint and mountpoint not in directory.parents:
                break
            try:
                limit = _positive_int((directory / name).read_text().strip())
            except OSError:
                continue
            # cgroup v1 reports an integer near LONG_MAX for unlimited.
            if limit is not None and limit < (1 << 60):
                limits.append(limit)
    return min(limits) // (1 << 20) if limits else None


def job_memory_limit_mib(environment=None, proc_self=Path("/proc/self")):
    """Return the tightest known job limit in MiB and its source."""
    env = os.environ if environment is None else environment
    limits = []
    cgroup_limit = _cgroup_memory_limit_mib(proc_self)
    if cgroup_limit is not None:
        limits.append((cgroup_limit, "Linux cgroup"))
    if env.get("SLURM_JOB_ID"):
        node_memory = _positive_int(env.get("SLURM_MEM_PER_NODE"))
        cpu_memory = _positive_int(env.get("SLURM_MEM_PER_CPU"))
        cpus_per_task = _positive_int(env.get("SLURM_CPUS_PER_TASK"))
        if node_memory is not None:
            limits.append((node_memory, "Slurm --mem"))
        elif cpu_memory is not None and cpus_per_task is not None:
            limits.append((cpu_memory * cpus_per_task, "Slurm --mem-per-cpu"))
    return min(limits, key=lambda item: item[0], default=(None, None))
