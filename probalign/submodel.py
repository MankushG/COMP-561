"""Evolutionary substitution models for the query given the (uncertain) ancestral base.
P(query base y | column i) = sum_a D_i(a) * M(a -> y).  A,C,G,T = 0,1,2,3; transitions: A<->G, C<->T."""
import numpy as np
from scipy.linalg import expm
from .model import C_MAX, MU_MIN

TS = np.array([2, 3, 0, 1])


def k2p_matrix(mu, kappa):
    """Kimura 2-parameter: total substitution probability mu; kappa = transition/transversion RATE ratio
    (kappa = 1 is Jukes-Cantor). P(transition) = mu*kappa/(kappa+2), each transversion mu/(kappa+2)."""
    mu = max(mu, MU_MIN)
    a, b = mu * kappa / (kappa + 2.0), mu / (kappa + 2.0)
    M = np.full((4, 4), b)
    M[np.arange(4), TS] = a
    np.fill_diagonal(M, 1.0 - mu)
    return M


def gtr_matrix(mu, rates=(1, 1, 1, 1, 1, 1), pi=(0.25, 0.25, 0.25, 0.25)):
    """General time-reversible model, scaled so that the expected substitution probability (under pi) is mu.
    rates = exchangeabilities (AC, AG, AT, CG, CT, GT). HKY: rates = (1, k, 1, 1, k, 1)."""
    pi = np.asarray(pi, dtype=np.float64)
    pi = pi / pi.sum()
    R = np.zeros((4, 4))
    idx = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for (i, j), r in zip(idx, rates):
        R[i, j] = R[j, i] = r
    Q = R * pi[None, :]
    np.fill_diagonal(Q, -Q.sum(1))
    mu = max(mu, MU_MIN)
    lo, hi = 0.0, 50.0
    for _ in range(60):  # bisection on branch length t
        t = 0.5 * (lo + hi)
        P = expm(Q * t)
        if 1.0 - (pi * np.diag(P)).sum() < mu:
            lo = t
        else:
            hi = t
    return expm(Q * 0.5 * (lo + hi))


def hky_matrix(mu, kappa, pi=(0.25, 0.25, 0.25, 0.25)):
    return gtr_matrix(mu, (1, kappa, 1, 1, kappa, 1), pi)


def column_likelihood(seq, conf, M, cpg_factor=1.0):
    """L x 4 matrix P(y | column i). With cpg_factor > 1, the transition out of a predicted CpG
    (C followed by G: C->T; G preceded by C: G->A) is cpg_factor times more likely for the predicted base."""
    L = len(seq)
    c = np.minimum(np.asarray(conf, dtype=np.float64), C_MAX)
    Mb = M[seq].copy()  # rows for the predicted base
    if cpg_factor != 1.0:
        cpg = np.zeros(L, dtype=bool)
        cpg[:-1] |= (seq[:-1] == 1) & (seq[1:] == 2)
        cpg[1:] |= (seq[1:] == 2) & (seq[:-1] == 1)
        w = np.nonzero(cpg)[0]
        ts = TS[seq[w]]
        max_ts = np.minimum(0.9, Mb[w, seq[w]] + Mb[w, ts] - 1e-6)
        boosted = np.minimum(Mb[w, ts] * cpg_factor, max_ts)
        Mb[w, seq[w]] -= boosted - Mb[w, ts]
        Mb[w, ts] = boosted
    tot = M.sum(0)[None, :] - M[seq]  # sum over the three other ancestral bases
    return c[:, None] * Mb + ((1.0 - c) / 3.0)[:, None] * tot


def pssm_evo(seq, conf, M, cpg_factor=1.0):
    """log2(P(y | column i) / 0.25) as float32 (bits)."""
    return np.log2(column_likelihood(seq, conf, M, cpg_factor) / 0.25).astype(np.float32)


def split_pssms(seq, conf, M, cpg_factor=1.0):
    """Return (S0, S1) float32[L, 4] bit-score matrices conditioned on the ancestral column being
    correct (Z_i = 0: predicted base b_i) vs wrong (Z_i = 1: uniform over the 3 other bases).
    Used by the Markov burst-error DP (glocal_burst_window)."""
    L = len(seq)
    Mb = M[seq].copy()
    if cpg_factor != 1.0:
        cpg = np.zeros(L, dtype=bool)
        cpg[:-1] |= (seq[:-1] == 1) & (seq[1:] == 2)
        cpg[1:] |= (seq[1:] == 2) & (seq[:-1] == 1)
        w = np.nonzero(cpg)[0]
        ts = TS[seq[w]]
        max_ts = np.minimum(0.9, Mb[w, seq[w]] + Mb[w, ts] - 1e-6)
        boosted = np.minimum(Mb[w, ts] * cpg_factor, max_ts)
        Mb[w, seq[w]] -= boosted - Mb[w, ts]
        Mb[w, ts] = boosted
    P1 = (M.sum(0)[None, :] - M[seq]) / 3.0
    return np.log2(Mb / 0.25).astype(np.float32), np.log2(P1 / 0.25).astype(np.float32)
