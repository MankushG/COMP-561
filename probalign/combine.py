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


def top_hit_features(hits, info, m, cap=15.0):
    """Evidence features for the best hit of a glocal searcher (used by LearnedSignificance)."""
    s = hits["score"]
    loc = info["local_scores"]
    ru = s[1] if len(s) > 1 else s[0] - cap
    rest = s[1:4].mean() if len(s) > 1 else s[0] - cap
    h = hits[0]
    return np.array([s[0], min(s[0] - ru, cap), min(s[0] - rest, cap), loc[0], loc[0] - s[0], (h["qend"] - h["qstart"]) / m,
                     np.log(m), s[0] / m, min(len(s), 10)], dtype=np.float64)

FEATURE_NAMES = ["glocal", "margin", "margin_mean234", "local", "local_minus_glocal", "coverage", "log_m", "glocal_per_base", "n_hits"]


class LearnedSignificance:
    """Percolator-style significance: a logistic model, trained to separate the top hits of real queries that
    are correct from the top hits of null queries, replaces the hand-built ranking score of the best hit.
    Only the best hit is returned (its score is the model's logit)."""

    def __init__(self, base, model):
        self.base, self.model = base, model

    def search(self, q):
        hits, info = self.base.search(q, return_info=True)
        if len(hits) == 0:
            return hits
        x = (top_hit_features(hits, info, len(q)) - self.model["mu"]) / self.model["sd"]
        out = hits[:1].copy()
        out["score"] = x @ self.model["w"][:-1] + self.model["w"][-1]
        return out
