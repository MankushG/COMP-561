"""Soft diagonal voting: every short-seed hit adds evidence to its diagonal band;
only the top bands are aligned. Evidence = PSSM log-odds of the seed (probability-aware: uncertain
columns vote weakly), optionally corrected by the k-mer's abundance in this genome (IDF-like)."""
import numpy as np
from numba import njit
from .index import lookup

BAND = 16


@njit(cache=True)
def _vote(S, q, k, ukeys, starts, pos, idf, mode, votes, touched):
    """mode 0: count hits; 1: PSSM seed score / k; 2: (PSSM seed score + idf[word]) / k, floored at 0.
    votes[(i - j + m) // BAND] accumulates. Returns number of touched bands."""
    m = len(q)
    nt = 0
    for j in range(m - k + 1):
        key = 0
        for t in range(k):
            key = key * 4 + q[j + t]
        u = lookup(ukeys, key | (((1 << k) - 1) << (2 * k)))
        if u < 0:
            continue
        for e in range(starts[u], starts[u + 1]):
            i = pos[e]
            if mode == 0:
                w = 1.0
            else:
                w = 0.0
                for t in range(k):
                    w += S[i + t, q[j + t]]
                if mode == 2:
                    w += idf[u]
                w /= k
                if w <= 0:
                    continue
            b = (i - j + m) // BAND
            if votes[b] == 0.0 and nt < len(touched):
                touched[nt] = b
                nt += 1
            votes[b] += w
    return nt


def idf_weights(ix, L):
    """log2(expected count under uniform / observed count) per indexed word (<= 0 for over-represented words)."""
    cnt = np.diff(ix.starts).astype(np.float64)
    return np.log2((L / 4.0 ** ix.k) / cnt).astype(np.float64)


class Voter:
    """ix must be a contiguous single-shape ML index (build_index(seq, conf, pattern=k))."""

    def __init__(self, S, ix, mode=1):
        assert ix.shapes.shape[0] == 1 and ix.span == ix.k
        self.S, self.ix, self.mode = S, ix, mode
        self.idf = idf_weights(ix, S.shape[0])
        self.votes = np.zeros((S.shape[0] + 8192) // BAND + 2, dtype=np.float64)
        self.touched = np.zeros(len(self.votes), dtype=np.int64)

    def top_bands(self, q, n):
        """Returns (band diagonals lo (= genome - query offset of the band start), votes), best first.
        Adjacent bands are summed pairwise so that a diagonal near a band edge is not split."""
        ix = self.ix
        m = len(q)
        nt = _vote(self.S, q, ix.k, ix.ukeys, ix.starts, ix.pos, self.idf, self.mode, self.votes, self.touched)
        tb = self.touched[:nt]
        v = self.votes[tb] + np.maximum(self.votes[tb + 1], self.votes[tb - 1])
        order = np.argsort(-v, kind="stable")[:n]
        out = tb[order] * BAND - m, v[order]
        self.votes[tb] = 0.0
        return out
