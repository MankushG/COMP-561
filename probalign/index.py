"""Probabilistic seed index supporting word enumeration and adaptive wildcard shapes."""
from dataclasses import dataclass
import numpy as np
from numba import njit
from .model import C_MAX

CONTIGUOUS = lambda k: np.arange(k, dtype=np.int64)


def parse_pattern(p):
    """'1101' -> offsets [0,1,3]; int k -> contiguous."""
    if isinstance(p, (int, np.integer)):
        return CONTIGUOUS(int(p))
    p = str(p)
    if p[0] != "1" or p[-1] != "1":
        raise ValueError("pattern must start and end with 1")
    return np.array([i for i, ch in enumerate(p) if ch == "1"], dtype=np.int64)


@njit(cache=True)
def _enumerate(seq, pm, pa, pattern, tau_abs, rho_rel, force_ml, counts, offs, pos, fill):
    """Count pass (fill=False: increments counts[key]) or fill pass (writes pos via cursor offs)."""
    L = len(seq)
    k = len(pattern)
    span = pattern[-1] + 1
    suf = np.empty(k + 1, dtype=np.float64)
    choice = np.empty(k, dtype=np.int64)  # next base to try at depth j
    keys = np.empty(k + 1, dtype=np.int64)
    probs = np.empty(k + 1, dtype=np.float64)
    total = 0
    for i in range(L - span + 1):
        suf[k] = 1.0
        mlkey = 0
        for j in range(k - 1, -1, -1):
            suf[j] = suf[j + 1] * pm[i + pattern[j]]
        for j in range(k):
            mlkey = mlkey * 4 + seq[i + pattern[j]]
        pmax = suf[0]
        thr = max(tau_abs, rho_rel * pmax)
        if pmax < thr:
            if force_ml:
                if fill:
                    pos[offs[mlkey]] = i
                    offs[mlkey] += 1
                else:
                    counts[mlkey] += 1
                total += 1
            continue
        # iterative DFS with branch-and-bound
        j = 0
        keys[0] = 0
        probs[0] = 1.0
        choice[0] = 0
        while j >= 0:
            if j == k:
                key = keys[k]
                if fill:
                    pos[offs[key]] = i
                    offs[key] += 1
                else:
                    counts[key] += 1
                total += 1
                j -= 1
                continue
            b = choice[j]
            if b == 4:
                j -= 1
                continue
            choice[j] = b + 1
            g = i + pattern[j]
            p = probs[j] * (pm[g] if b == seq[g] else pa[g])
            if p * suf[j + 1] >= thr:
                keys[j + 1] = keys[j] * 4 + b
                probs[j + 1] = p
                j += 1
                if j < k:
                    choice[j] = 0
    return total


@dataclass
class SeedIndex:
    pattern: np.ndarray
    offs: np.ndarray  # int64[4^k + 1]
    pos: np.ndarray  # int32[n_entries], genome start of the window
    n_windows: int
    params: dict

    @property
    def k(self):
        return len(self.pattern)

    @property
    def span(self):
        return int(self.pattern[-1]) + 1

    @property
    def n_entries(self):
        return len(self.pos)

    @property
    def expansion(self):
        """index entries per genome window (1.0 = ML-only index)"""
        return self.n_entries / self.n_windows


def build_index(seq, conf, pattern=11, tau_abs=0.0, rho_rel=1.0, force_ml=True):
    """Index words with P(w) >= max(tau_abs, rho_rel * P(ML word)); with force_ml the ML word
    is always indexed. Defaults give the classical ML-only index.
      ML-only:        tau_abs=0, rho_rel=1
      absolute tau:   tau_abs=tau, rho_rel=0, force_ml=False (or True: 'abs+ml')
      relative rho:   tau_abs=0, rho_rel=rho"""
    pattern = parse_pattern(pattern)
    k = len(pattern)
    c = np.minimum(conf, C_MAX)
    pm = c.astype(np.float64)
    pa = (1.0 - c) / 3.0
    # tiny slack so that the ML word passes its own relative threshold despite rounding
    rho = rho_rel * (1 - 1e-12)
    counts = np.zeros(4 ** k + 1, dtype=np.int64)
    dummy = np.zeros(1, dtype=np.int32)
    total = _enumerate(seq, pm, pa, pattern, tau_abs, rho, force_ml, counts, counts, dummy, False)
    offs = np.zeros(4 ** k + 1, dtype=np.int64)
    np.cumsum(counts[:-1], out=offs[1:])
    pos = np.empty(total, dtype=np.int32)
    cursor = offs.copy()
    _enumerate(seq, pm, pa, pattern, tau_abs, rho, force_ml, counts, cursor, pos, True)
    return SeedIndex(pattern, offs, pos, len(seq) - int(pattern[-1]),
                     {"tau_abs": tau_abs, "rho_rel": rho_rel, "force_ml": force_ml})


@njit(cache=True)
def seed_hits(q, offs, pos, pattern):
    """All (query offset j, genome window start i) seed matches."""
    m = len(q)
    k = len(pattern)
    span = pattern[-1] + 1
    n = 0
    for j in range(m - span + 1):
        key = 0
        for t in range(k):
            key = key * 4 + q[j + pattern[t]]
        n += offs[key + 1] - offs[key]
    out = np.empty((n, 2), dtype=np.int64)
    n = 0
    for j in range(m - span + 1):
        key = 0
        for t in range(k):
            key = key * 4 + q[j + pattern[t]]
        for e in range(offs[key], offs[key + 1]):
            out[n, 0] = j
            out[n, 1] = pos[e]
            n += 1
    return out
