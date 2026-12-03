"""Read the Counting QC data consumed by Summarising."""

import json
import math


def load_read_stats(path):
    try:
        with open(path, encoding="utf-8") as handle:
            data = json.load(handle)
        if not isinstance(data, dict) or not isinstance(data.get("read_stats"), dict):
            raise ValueError("expected a read_stats object")
        for well, counts in data["read_stats"].items():
            if not isinstance(counts, dict) or not counts or any(
                type(value) is not int or value < 0 for value in counts.values()
            ):
                raise ValueError(f"invalid read counts for {well}")
        for key in ("coverage_umi", "coverage_int"):
            bins = data.get(key)
            if not isinstance(bins, list) or len(bins) != 100 or any(
                type(value) not in (int, float) or not math.isfinite(value) or value < 0
                for value in bins
            ):
                raise ValueError(f"{key} must contain 100 nonnegative finite values")
        return data
    except (OSError, ValueError, OverflowError) as exc:
        raise RuntimeError(f"Invalid Counting QC input {path}: {exc}. Restore it or rerun Counting.") from exc
