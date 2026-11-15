"""Top-1 sensitivity at a fixed false-positive rate."""
import numpy as np
from .evaluate import score_query


def calibrate_thresholds(null_top_scores, alpha=0.01):
    """null_top_scores: {length: array of best ranking score per null query (-inf if no hit)}.
    Returns (lengths, thresholds): the (1 - alpha) quantile per length."""
    Ls = np.array(sorted(null_top_scores), dtype=np.float64)
    th = np.array([np.quantile(np.asarray(null_top_scores[int(L)], dtype=np.float64), 1 - alpha, method="higher") for L in Ls])
    return Ls, th


def threshold_for(m, Ls, th):
    """Threshold for query length m: linear interpolation in log(m), clamped at the ends."""
    return float(np.interp(np.log(m), np.log(Ls), th))


def sensitivity_at_fpr(all_hits, queries, truth, Ls, th):
    """Returns per-query credit (frozen evaluator's top-1 rule applied to the hits that pass the threshold)."""
    out = np.zeros(len(all_hits))
    for i, (h, q) in enumerate(zip(all_hits, queries)):
        if len(h) == 0:
            continue
        t = threshold_for(len(q), Ls, th)
        top = h[h["score"] >= h["score"].max() - 1e-9]  # only the best-scoring hit(s) can be "the" answer
        top = top[top["score"] > t]
        if len(top):
            out[i] = score_query(top, int(truth["start"][i]), int(truth["end"][i]), int(truth["strand"][i]))["top1"]
    return out


def false_positive_rate(null_hits, queries, Ls, th):
    """Fraction of null queries with a best hit above the threshold."""
    return float(np.mean([len(h) > 0 and h["score"].max() > threshold_for(len(q), Ls, th) for h, q in zip(null_hits, queries)]))
