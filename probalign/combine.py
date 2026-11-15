"""Wrappers that combine searchers."""
import numpy as np
from .genome import revcomp
from .sw import glocal_window
from .metric import threshold_for


class LengthAdaptive:
    """Use a different searcher (seed size) depending on query length: `table` = [(max_len, searcher), ...]
    sorted by max_len; the last entry catches everything longer."""

    def __init__(self, table):
        self.table = table

    def pick(self, m):
        for mx, se in self.table:
            if m <= mx:
                return se
        return self.table[-1][1]

    def search(self, q):
        return self.pick(len(q)).search(q)


class MultiMuGlocal:
    """Re-rank the hits of a glocal searcher by max over scorer divergences mu of
    (glocal score under mu) - (null threshold of that mu at this query length), i.e. each mu's score is put on
    its own calibrated scale before taking the best. `scales` = {mu: (S_mu, Ls, th)}."""

    def __init__(self, base, scales):
        self.base, self.scales = base, scales

    def search(self, q):
        hits = self.base.search(q)
        if len(hits) == 0:
            return hits
        L, m = self.base.S.shape[0], len(q)
        rc = revcomp(q)
        best = np.full(len(hits), -np.inf)
        for S, Ls, th in self.scales.values():
            t = threshold_for(m, Ls, th)
            for i, h in enumerate(hits):
                pad = m - (h["qend"] - h["qstart"]) + 8
                a, b = max(0, h["gstart"] - pad), min(L, h["gend"] + pad)
                g = glocal_window(S[a:b], q if h["strand"] == 1 else rc, self.base.go, self.base.ge) - t
                if g > best[i]:
                    best[i] = g
        hits = hits.copy()
        hits["score"] = best
        return hits[np.argsort(-best, kind="stable")]
