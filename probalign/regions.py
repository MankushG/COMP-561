"""Interval helpers for query sets whose origins must stay inside (or outside) given genome chunks.
Intervals are (n, 2) int arrays of 0-based half-open [lo, hi), sorted and non-overlapping."""
import numpy as np


def complement(iv, lo, hi):
    """Intervals of [lo, hi) not covered by iv."""
    out, p = [], lo
    for a, b in np.asarray(iv).reshape(-1, 2):
        a, b = max(a, lo), min(b, hi)
        if b <= a:
            continue
        if a > p:
            out.append((p, a))
        p = max(p, b)
    if p < hi:
        out.append((p, hi))
    return np.array(out, dtype=np.int64).reshape(-1, 2)


def overlaps(iv, start, end):
    """Boolean array: does [start[i], end[i]) overlap any interval of iv?"""
    iv = np.asarray(iv).reshape(-1, 2)
    start = np.asarray(start)
    end = np.asarray(end)
    k = np.searchsorted(iv[:, 1], start, side="right")  # first interval ending after start
    ok = k < len(iv)
    out = np.zeros(len(start), dtype=bool)
    out[ok] = iv[k[ok], 0] < end[ok]
    return out


def sample_interval(iv, length, rng):
    """Pick one interval with probability proportional to its number of valid starts for `length`."""
    iv = np.asarray(iv).reshape(-1, 2)
    w = np.maximum(iv[:, 1] - iv[:, 0] - length + 1, 0).astype(np.float64)
    if w.sum() <= 0:
        raise ValueError("no interval is long enough")
    a, b = iv[rng.choice(len(iv), p=w / w.sum())]
    return int(a), int(b)


def start_mask(iv, length, L):
    """Boolean mask over genome positions: True where a segment [s, s+length) lies inside one interval."""
    m = np.zeros(L, dtype=bool)
    for a, b in np.asarray(iv).reshape(-1, 2):
        if b - length + 1 > a:
            m[a:b - length + 1] = True
    return m
