"""Probabilistic seed index supporting word enumeration and adaptive wildcard shapes."""
from dataclasses import dataclass
import itertools
import numpy as np
from numba import njit
from .model import C_MAX


def parse_pattern(p):
    """'1101' -> offsets [0,1,3]; int k -> contiguous."""
    if isinstance(p, (int, np.integer)):
        return np.arange(int(p), dtype=np.int64)
    p = str(p)
    if p[0] != "1" or p[-1] != "1":
        raise ValueError("pattern must start and end with 1")
    return np.array([i for i, ch in enumerate(p) if ch == "1"], dtype=np.int64)


def shape_family(k, g):
    """All shapes with k care positions and at most g interior wildcards (F x k offsets)."""
    shapes = []
    for gp in range(g + 1):
        span = k + gp
        for drop in itertools.combinations(range(1, span - 1), gp):
            shapes.append([o for o in range(span) if o not in drop])
    return np.array(shapes, dtype=np.int64)


def shape_mask(offsets):
    return int(sum(1 << int(o) for o in offsets))


@njit(cache=True)
def _enumerate(seq, pm, pa, shapes, wild_gain, tau_abs, rho_rel, force_ml, keys_out, pos_out, fill):
    """Enumerate index entries. Each window start i is indexed under ONE shape of the family:
    the shape with the largest ML-word mass, but shape 0 (the default shape) is kept unless
    another shape beats it by more than a factor wild_gain. Returns the number of entries."""
    L = len(seq)
    F, k = shapes.shape
    pat = np.empty(k, dtype=np.int64)
    suf = np.empty(k + 1, dtype=np.float64)
    choice = np.empty(k, dtype=np.int64)
    keys = np.empty(k + 1, dtype=np.int64)
    probs = np.empty(k + 1, dtype=np.float64)
    total = 0
    for i in range(L):
        bf = -1
        best = 0.0
        for f in range(F):
            if i + shapes[f, k - 1] >= L:
                continue
            mass = 1.0
            for j in range(k):
                mass *= pm[i + shapes[f, j]]
            if bf < 0:
                bf = f
                best = mass
                if f == 0:
                    best = mass * wild_gain  # handicap for non-default shapes
            elif mass > best:
                bf = f
                best = mass
        if bf < 0:
            continue
        for j in range(k):
            pat[j] = shapes[bf, j]
        mask = 0
        for j in range(k):
            mask |= 1 << pat[j]
        prefix = mask << (2 * k)
        suf[k] = 1.0
        mlkey = 0
        for j in range(k - 1, -1, -1):
            suf[j] = suf[j + 1] * pm[i + pat[j]]
        for j in range(k):
            mlkey = mlkey * 4 + seq[i + pat[j]]
        pmax = suf[0]
        thr = max(tau_abs, rho_rel * pmax)
        if pmax < thr:
            if force_ml:
                if fill:
                    keys_out[total] = prefix | mlkey
                    pos_out[total] = i
                total += 1
            continue
        j = 0
        keys[0] = 0
        probs[0] = 1.0
        choice[0] = 0  # DFS with branch-and-bound
        while j >= 0:
            if j == k:
                if fill:
                    keys_out[total] = prefix | keys[k]
                    pos_out[total] = i
                total += 1
                j -= 1
                continue
            b = choice[j]
            if b == 4:
                j -= 1
                continue
            choice[j] = b + 1
            gpos = i + pat[j]
            p = probs[j] * (pm[gpos] if b == seq[gpos] else pa[gpos])
            if p * suf[j + 1] >= thr:
                keys[j + 1] = keys[j] * 4 + b
                probs[j + 1] = p
                j += 1
                if j < k:
                    choice[j] = 0
    return total


@dataclass
class SeedIndex:
    shapes: np.ndarray  # int64[F, k] care offsets
    spans: np.ndarray  # int64[F]
    prefixes: np.ndarray  # int64[F] = shape mask << 2k
    ukeys: np.ndarray  # int64[U] sorted combined keys
    starts: np.ndarray  # int64[U + 1]
    pos: np.ndarray  # int32[n_entries] genome window starts
    n_windows: int
    params: dict

    @property
    def k(self):
        return self.shapes.shape[1]

    @property
    def span(self):
        """shortest shape span (queries shorter than this cannot be seeded)"""
        return int(self.spans.min())

    @property
    def n_entries(self):
        return len(self.pos)

    @property
    def expansion(self):
        """index entries per genome window (1.0 = one word per window)"""
        return self.n_entries / self.n_windows

    def shape_usage(self):
        """fraction of entries per number of wildcards"""
        nw = self.spans - self.k
        which = np.searchsorted(self.prefixes_sorted, self.ukeys >> (2 * self.k) << (2 * self.k))
        cnt = np.diff(self.starts)
        out = {}
        for w in np.unique(nw):
            sel = np.isin(which, np.nonzero(nw[self.order] == w)[0])
            out[int(w)] = float(cnt[sel].sum() / max(1, self.n_entries))
        return out

    def __post_init__(self):
        self.order = np.argsort(self.prefixes)
        self.prefixes_sorted = self.prefixes[self.order]


def build_index(seq, conf, pattern=11, g=0, tau_abs=0.0, rho_rel=1.0, force_ml=True, wild_gain=1.05, family=None):
    """pattern: int k (contiguous; with g > 0 the family of all shapes with <= g interior
    wildcards) or a fixed '1101..' string. family: explicit list of patterns (first = default
    shape); each window is indexed under its best shape (see _enumerate).
    Words with P(w) >= max(tau_abs, rho_rel * P(ML word)) are indexed under the window's shape;
    with force_ml the ML word always is. Defaults: classical ML-only contiguous index.
      ML-only:       tau_abs=0, rho_rel=1          absolute tau: tau_abs=tau, rho_rel=0
      relative rho:  tau_abs=0, rho_rel=rho        adaptive:     g >= 1 or family=[...]"""
    if family is not None:
        shapes = np.array([parse_pattern(p) for p in family], dtype=np.int64)
    elif isinstance(pattern, (int, np.integer)):
        shapes = shape_family(int(pattern), g)
    else:
        shapes = parse_pattern(pattern)[None, :].copy()
    k = shapes.shape[1]
    c = np.minimum(conf, C_MAX)
    pm = c.astype(np.float64)
    pa = (1.0 - c) / 3.0
    rho = rho_rel * (1 - 1e-12)  # slack so the ML word passes its own relative threshold
    args = (seq, pm, pa, shapes, wild_gain, tau_abs, rho, force_ml)
    total = _enumerate(*args, np.zeros(1, dtype=np.int64), np.zeros(1, dtype=np.int32), False)
    keys = np.empty(total, dtype=np.int64)
    pos = np.empty(total, dtype=np.int32)
    _enumerate(*args, keys, pos, True)
    order = np.argsort(keys, kind="stable")
    keys = keys[order]
    pos = pos[order]
    ukeys, first = np.unique(keys, return_index=True)
    starts = np.concatenate([first, [total]]).astype(np.int64)
    spans = shapes[:, -1] + 1
    prefixes = np.array([shape_mask(s) << (2 * k) for s in shapes], dtype=np.int64)
    return SeedIndex(shapes, spans, prefixes, ukeys, starts, pos, len(seq) - int(spans.min()) + 1,
                     {"pattern": str(pattern), "g": g, "tau_abs": tau_abs, "rho_rel": rho_rel,
                      "force_ml": force_ml, "wild_gain": wild_gain, "family": family})


@njit(cache=True)
def lookup(ukeys, key):
    """index of key in sorted ukeys, or -1"""
    lo = 0
    hi = len(ukeys)
    while lo < hi:
        mid = (lo + hi) >> 1
        if ukeys[mid] < key:
            lo = mid + 1
        else:
            hi = mid
    if lo < len(ukeys) and ukeys[lo] == key:
        return lo
    return -1


@njit(cache=True)
def _seed_hits(q, shapes, spans, prefixes, ukeys, starts, pos, out):
    m = len(q)
    F, k = shapes.shape
    n = 0
    for j in range(m):
        for f in range(F):
            if j + spans[f] > m:
                continue
            key = 0
            for t in range(k):
                key = key * 4 + q[j + shapes[f, t]]
            u = lookup(ukeys, prefixes[f] | key)
            if u >= 0:
                for e in range(starts[u], starts[u + 1]):
                    if n < out.shape[0]:
                        out[n, 0] = j
                        out[n, 1] = pos[e]
                    n += 1
    return n


def seed_hits(q, ix):
    """All (query offset j, genome window start i) seed matches (over all shapes)."""
    out = np.empty((4096, 2), dtype=np.int64)
    n = _seed_hits(q, ix.shapes, ix.spans, ix.prefixes, ix.ukeys, ix.starts, ix.pos, out)
    if n > len(out):
        out = np.empty((n, 2), dtype=np.int64)
        _seed_hits(q, ix.shapes, ix.spans, ix.prefixes, ix.ukeys, ix.starts, ix.pos, out)
    return out[:n]
