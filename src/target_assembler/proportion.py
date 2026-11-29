from __future__ import annotations

import math
from collections import defaultdict
from statistics import mean, stdev
from typing import Iterable

from .models import HMMHit


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> int:
    ordered = sorted((min(a, b), max(a, b)) for a, b in intervals)
    if not ordered:
        return 0
    total = 0
    start, end = ordered[0]
    for next_start, next_end in ordered[1:]:
        if next_start <= end + 1:
            end = max(end, next_end)
        else:
            total += end - start + 1
            start, end = next_start, next_end
    return total + end - start + 1


def hit_nucleotides(hits: Iterable[HMMHit], metric: str) -> int:
    by_read: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for hit in hits:
        if metric == "aligned_nt":
            by_read[hit.target].append((hit.ali_from, hit.ali_to))
        elif metric == "envelope_nt":
            by_read[hit.target].append((hit.env_from, hit.env_to))
        else:
            raise ValueError(f"Unknown interval metric: {metric}")
    return sum(merge_intervals(intervals) for intervals in by_read.values())


# Two-sided 95 % quantiles of Student's t, df 1-30, then 40, 60, 120 and the normal
# limit (standard tables). Between table points the value is interpolated in 1/df.
_T975 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228,
    11: 2.201, 12: 2.179, 13: 2.160, 14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093,
    20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060, 26: 2.056, 27: 2.052, 28: 2.048,
    29: 2.045, 30: 2.042, 40: 2.021, 60: 2.000, 120: 1.980,
}


def t975(df: int) -> float:
    """97.5 % quantile of Student's t with df degrees of freedom (the 95 % interval)."""
    if df < 1:
        raise ValueError("df must be at least 1")
    if df in _T975:
        return _T975[df]
    points = sorted(_T975)
    if df > points[-1]:
        low, high, t_low, t_high = points[-1], math.inf, _T975[points[-1]], 1.960
    else:
        low = max(p for p in points if p < df)
        high = min(p for p in points if p > df)
        t_low, t_high = _T975[low], _T975[high]
    x, x_low, x_high = 1.0 / df, 1.0 / low, (0.0 if high == math.inf else 1.0 / high)
    return t_high + (t_low - t_high) * (x - x_high) / (x_low - x_high)


def summarise_replicates(values: list[float]) -> dict[str, float | int | None]:
    if not values:
        return {"replicates": 0, "mean": None, "sd": None, "ci95_low": None, "ci95_high": None}
    average = mean(values)
    if len(values) == 1:
        return {"replicates": 1, "mean": average, "sd": None, "ci95_low": None, "ci95_high": None}
    deviation = stdev(values)
    # Student's t, not the normal 1.96: with the 2-10 replicates used in practice the
    # normal quantile gives an interval up to 6.5x too narrow (n = 2: 12.706 / 1.96).
    margin = t975(len(values) - 1) * deviation / (len(values) ** 0.5)
    return {
        "replicates": len(values),
        "mean": average,
        "sd": deviation,
        "ci95_low": average - margin,
        "ci95_high": average + margin,
    }

