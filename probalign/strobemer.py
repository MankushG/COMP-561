"""Confidence-guided strobemers (confstrobes) for indel- and uncertainty-tolerant seeding on a probabilistic genome.
At each genome position i, strobe 1 is the ks-mer at i and strobe 2 is placed at the offset o in [w_min, w_max]
maximizing ancestral confidence mass prod(conf[i+o : i+o+ks]) (or minimizing hash for standard randstrobes).
One index entry per genome position (expansion = 1.0x); query probes all offsets in [w_min, w_max] so indels
of up to (w_max - w_min) bp between the two strobes still generate exact seed hits."""
from dataclasses import dataclass
import numpy as np
from numba import njit
from .model import C_MAX
from .index import lookup


@njit(cache=True)
def _build_strobes(seq, pm, ks, w_min, w_max, mode):
    """mode 0 = confidence-guided (confstrobes): pick offset maximizing strobe-2 confidence mass;
    mode 1 = standard randstrobe: pick offset minimizing simple mixing hash of (k1, k2) (ignores confidence);
    mode 2 = fixed offset w_min (spaced-pair control)."""
    L = len(seq)
    n = L - w_max - ks + 1
    keys = np.empty(n, dtype=np.int64)
    pos = np.empty(n, dtype=np.int32)
    mask = (1 << (2 * ks)) - 1
    # Precompute ks-mer codes and confidence masses
    kmer = np.empty(L - ks + 1, dtype=np.int64)
    mass = np.empty(L - ks + 1, dtype=np.float64)
    code = 0
    for i in range(L):
        code = ((code << 2) | int(seq[i])) & mask
        if i >= ks - 1:
            kmer[i - ks + 1] = code
    for i in range(L - ks + 1):
        p = 1.0
        for t in range(ks):
            p *= pm[i + t]
        mass[i] = p
    shift = 2 * ks
    for i in range(n):
        k1 = kmer[i]
        best_o = w_min
        if mode == 0:
            best_v = -1.0
            for o in range(w_min, w_max + 1):
                v = mass[i + o]
                if v > best_v:
                    best_v = v
                    best_o = o
        elif mode == 1:
            best_h = np.uint64(18446744073709551615)
            for o in range(w_min, w_max + 1):
                h = (np.uint64(k1) * np.uint64(0x9E3779B97F4A7C15) ^ (np.uint64(kmer[i + o]) * np.uint64(0xBF58476D1CE4E5B9)))
                h ^= h >> np.uint64(30)
                if h < best_h:
                    best_h = h
                    best_o = o
        keys[i] = (k1 << shift) | kmer[i + best_o]
        pos[i] = i
    return keys, pos


@dataclass
class StrobeIndex:
    ks: int
    w_min: int
    w_max: int
    mode: str
    ukeys: np.ndarray
    starts: np.ndarray
    pos: np.ndarray
    n_windows: int


def build_strobe_index(seq, conf, ks=5, w_min=6, w_max=13, mode="conf"):
    """mode: 'conf' (confidence-guided), 'rand' (hash randstrobe), 'fixed' (fixed offset w_min)."""
    mcode = {"conf": 0, "rand": 1, "fixed": 2}[mode]
    pm = np.minimum(np.asarray(conf, dtype=np.float64), C_MAX)
    keys, pos = _build_strobes(seq, pm, ks, w_min, w_max, mcode)
    order = np.argsort(keys, kind="stable")
    keys, pos = keys[order], pos[order]
    ukeys, first = np.unique(keys, return_index=True)
    starts = np.concatenate([first, [len(keys)]]).astype(np.int64)
    return StrobeIndex(ks, w_min, w_max, mode, ukeys, starts, pos, len(keys))


@njit(cache=True)
def _strobe_hits(q, ks, w_min, w_max, ukeys, starts, pos, out):
    m = len(q)
    if m < w_min + ks:
        return 0
    mask = (1 << (2 * ks)) - 1
    kmer = np.empty(m - ks + 1, dtype=np.int64)
    code = 0
    for j in range(m):
        code = ((code << 2) | int(q[j])) & mask
        if j >= ks - 1:
            kmer[j - ks + 1] = code
    shift = 2 * ks
    n = 0
    cap = out.shape[0]
    for j in range(m - w_min - ks + 1):
        k1 = kmer[j]
        hi = m - ks - j
        if hi > w_max:
            hi = w_max
        for o in range(w_min, hi + 1):
            u = lookup(ukeys, (k1 << shift) | kmer[j + o])
            if u >= 0:
                for e in range(starts[u], starts[u + 1]):
                    if n < cap:
                        out[n, 0] = j
                        out[n, 1] = pos[e]
                    n += 1
    return n


def strobe_hits(q, ix):
    """All (query start j, genome start i) strobe matches across offsets [w_min, w_max]."""
    out = np.empty((4096, 2), dtype=np.int64)
    n = _strobe_hits(q, ix.ks, ix.w_min, ix.w_max, ix.ukeys, ix.starts, ix.pos, out)
    if n > len(out):
        out = np.empty((n, 2), dtype=np.int64)
        _strobe_hits(q, ix.ks, ix.w_min, ix.w_max, ix.ukeys, ix.starts, ix.pos, out)
    return out[:n]
