"""Karlin-Altschul statistics fitted on random queries, E-values, mapping posterior."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize
from .genome import revcomp
from .sw import sw_scan_batch
from .simulate import random_queries


def null_maxima(S, go, ge, lengths, n_per, rng, queries=None):
    """Best exhaustive local score over both strands for random queries.
    Returns {m: float array[n_per]}. `queries` ({m: list}) overrides random generation."""
    out = {}
    for m in lengths:
        qs = queries[m] if queries is not None else random_queries(n_per, m, rng)
        both = []
        for q in qs:
            both.append(np.ascontiguousarray(q))
            both.append(revcomp(q))
        off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
        ps, pe, cnt = sw_scan_batch(S, np.concatenate(both), off, go, ge, np.zeros(len(both), dtype=np.float32), 2)
        best = np.where(cnt > 0, ps.max(axis=1), 0.0)
        out[m] = best.reshape(-1, 2).max(axis=1).astype(np.float64)
    return out


def fit_gumbel(maxima, n, edge=True):
    """ML fit of P(Smax <= x | m) = exp(-K * max(m - beta, 1) * n * exp(-lambda x)), pooled over m.
    `maxima` = {m: scores}; n = database length searched (2L for both strands). beta is a
    finite-length (edge-effect) correction: a random HSP of the typical maximal score spans
    ~beta query positions, so only m - beta start positions are available (E1b). edge=False
    fixes beta = 0 (classical two-parameter form). Returns (lambda per bit, K, beta)."""
    ms = np.concatenate([np.full(len(v), m, dtype=np.float64) for m, v in maxima.items()])
    xs = np.concatenate([np.asarray(v, dtype=np.float64) for v in maxima.values()])
    bmax = ms.min() - 1.0

    def nll(theta):
        lam, lnK = np.exp(theta[0]), theta[1]
        beta = bmax / (1.0 + np.exp(-theta[2])) if edge else 0.0  # 0 < beta < min(m) - 1
        z = lnK + np.log((ms - beta) * n) - lam * xs
        return -(np.log(lam) + z - np.exp(z)).sum()

    sd = xs.std() if xs.std() > 0 else 1.0
    lam0 = np.pi / (sd * np.sqrt(6))
    best = None
    for l0 in (lam0, 0.693, 0.5 * lam0):
        for t0 in ((-1.0, 0.0, 1.0) if edge else (0.0,)):
            lnK0 = l0 * xs.mean() - np.log(ms.mean() * n)
            r = minimize(nll, [np.log(l0), lnK0, t0], method="Nelder-Mead",
                         options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 8000})
            if best is None or r.fun < best.fun:
                best = r
    beta = float(bmax / (1.0 + np.exp(-best.x[2]))) if edge else 0.0
    return float(np.exp(best.x[0])), float(np.exp(best.x[1])), beta


@dataclass
class KAStats:
    lam: float  # per bit
    K: float
    n: int  # effective database length (2L)
    beta: float = 0.0  # edge correction: effective query length = max(m - beta, 1)

    def space(self, m):
        return self.K * np.maximum(np.asarray(m, dtype=np.float64) - self.beta, 1.0) * self.n

    def evalue(self, score, m):
        return self.space(m) * np.exp(-self.lam * np.asarray(score, dtype=np.float64))

    def min_score(self, m, evalue=10.0):
        return float(np.log(self.space(m) / evalue) / self.lam)

    def posterior(self, scores, m):
        """P(hit j is the true origin | query) = w_j / (sum_k w_k + K m' n), w = exp(lambda S).
        K m' n is the expected null mass (for a single hit: posterior = 1 / (1 + E))."""
        s = np.asarray(scores, dtype=np.float64)
        if len(s) == 0:
            return s
        ref = s.max()
        w = np.exp(self.lam * (s - ref))
        return w / (w.sum() + float(self.space(m)) * np.exp(-self.lam * ref))


@dataclass
class POTTailStats:
    """Peaks-Over-Threshold right-tail exponential E-value model for composition-adjusted scores.
    Avoids bulk left-tail truncation bias in full-sample Gumbel MLE when scores are soft-clipped or floor-truncated:
    E(s) = exp(-lam * (s - mu_eff)) = p_tail * exp(-lam * (s - u))."""
    lam: float     # right-tail decay rate (per bit)
    mu_eff: float  # effective location where E(mu_eff) = 1.0
    u: float       # exceedance threshold
    p_tail: float  # tail fraction P(S > u) used for fitting

    def evalue(self, score):
        return np.exp(-self.lam * (np.asarray(score, dtype=np.float64) - self.mu_eff))

    def pvalue(self, score):
        return -np.expm1(-self.evalue(score))

    def min_score(self, evalue=0.01):
        return float(self.mu_eff - np.log(evalue) / self.lam)

    def posterior(self, scores):
        """Approximate multi-hit mapping posterior w_j / (sum_k w_k + E_null(ref))."""
        s = np.asarray(scores, dtype=np.float64)
        if len(s) == 0:
            return s
        ref = s.max()
        w = np.exp(self.lam * (s - ref))
        return w / (w.sum() + float(self.evalue(ref)))


def fit_pot_tail(scores, p_tail=0.10):
    """Fit POTTailStats from finite null maximum scores using the top `p_tail` quantile exceedances."""
    xs = np.asarray(scores, dtype=np.float64)
    xs = xs[np.isfinite(xs)]
    if len(xs) < 20:
        raise ValueError("need at least 20 finite null scores to fit POT right tail")
    u = float(np.quantile(xs, 1.0 - p_tail))
    exc = xs[xs > u] - u
    if len(exc) < 5 or exc.mean() <= 0:
        raise ValueError("insufficient positive exceedances above threshold u")
    lam = 1.0 / float(exc.mean())
    mu_eff = u + float(np.log(p_tail)) / lam
    return POTTailStats(lam=lam, mu_eff=mu_eff, u=u, p_tail=float(p_tail))
