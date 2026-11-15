"""Alignment hit representation and evaluation metrics."""
import math
import numpy as np
from scipy.stats import binomtest

HIT_DTYPE = np.dtype([("gstart", np.int64), ("gend", np.int64), ("qstart", np.int32), ("qend", np.int32),
                      ("strand", np.int8), ("score", np.float64), ("evalue", np.float64)])


def is_correct(gstart, gend, strand, tstart, tend, tstrand, min_frac=0.5):
    """Same strand and overlap >= min_frac of the shorter of (hit, truth) intervals."""
    if strand != tstrand:
        return False
    ov = min(gend, tend) - max(gstart, tstart)
    shorter = min(gend - gstart, tend - tstart)
    return shorter > 0 and ov >= min_frac * shorter


def wilson_ci(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def score_query(hits, tstart, tend, tstrand, e_thresholds=(1e-3, 10.0)):
    """Per-query outcome. top1 gives fractional credit 1/t when t hits tie for the best
    score and one is correct (expected value of random tie-breaking)."""
    res = {"top1": 0.0, "n_hits": len(hits), "true_score": float("nan"), "true_evalue": float("nan"),
           "best_wrong_score": float("nan")}
    for e in e_thresholds:
        res[f"found@{e:g}"] = False
        res[f"false@{e:g}"] = 0
    if len(hits) == 0:
        return res
    ok = np.array([is_correct(h["gstart"], h["gend"], h["strand"], tstart, tend, tstrand) for h in hits])
    sc = hits["score"]
    top = sc.max()
    tied = np.isclose(sc, top, rtol=0, atol=1e-6)
    if ok[tied].any():
        res["top1"] = 1.0 / tied.sum()
    if ok.any():
        i = np.nonzero(ok)[0][np.argmax(sc[ok])]
        res["true_score"] = float(sc[i])
        res["true_evalue"] = float(hits["evalue"][i])
    if (~ok).any():
        res["best_wrong_score"] = float(sc[~ok].max())
    for e in e_thresholds:
        sig = hits["evalue"] <= e
        res[f"found@{e:g}"] = bool((ok & sig).any())
        res[f"false@{e:g}"] = int((~ok & sig).sum())
    return res


def evaluate(all_hits, truth, e_thresholds=(1e-3, 10.0)):
    """all_hits: list (one per query) of HIT_DTYPE arrays. truth: dict with start/end/strand.
    Returns (summary dict, per-query list)."""
    n = len(all_hits)
    per = [score_query(all_hits[i], int(truth["start"][i]), int(truth["end"][i]), int(truth["strand"][i]),
                       e_thresholds) for i in range(n)]
    top1 = sum(p["top1"] for p in per)
    summ = {"n": n, "top1": top1 / n if n else float("nan"), "top1_ci": wilson_ci(top1, n)}
    for e in e_thresholds:
        k = sum(p[f"found@{e:g}"] for p in per)
        summ[f"recall@{e:g}"] = k / n if n else float("nan")
        summ[f"recall@{e:g}_ci"] = wilson_ci(k, n)
        summ[f"false_per_query@{e:g}"] = sum(p[f"false@{e:g}"] for p in per) / n if n else float("nan")
    return summ, per


def mcnemar(a, b):
    """Exact McNemar test on paired boolean outcomes. Returns (a_only, b_only, p)."""
    a = np.asarray(a) > 0.5
    b = np.asarray(b) > 0.5
    n10 = int((a & ~b).sum())
    n01 = int((~a & b).sum())
    p = 1.0 if n10 + n01 == 0 else binomtest(n10, n10 + n01, 0.5).pvalue
    return n10, n01, float(p)
