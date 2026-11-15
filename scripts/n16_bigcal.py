"""Rigor check: calibrate the 1%-FPR threshold on a much larger null set (5,000 shuffled genomic segments per length,
new seed) and re-measure v7 and v3 on dev/devval, plus the realised FPR on a further 1,500 fresh nulls per length."""
import numpy as np
import v6
from probalign import metric
from common import load, make_searcher, SEEDINGS
from loop_common import parallel_run, qset, compare

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(600613)
cal = {m: [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 5000)] for m in (30, 50, 100, 200)}
fresh = {m: [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 1500)] for m in (30, 50, 100, 200)}
M = {"v7": v6.build("marginal", margin=0.0, prune=0.3).search,
     "v3": make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"]).search}
R = {}
for name, fn in M.items():
    run = parallel_run(fn)
    tops = {m: [h["score"].max() if len(h) else -np.inf for h in run(qs)] for m, qs in cal.items()}
    Ls, th = metric.calibrate_thresholds(tops, 0.01)
    fpr = [metric.false_positive_rate(run(qs), qs, Ls, th) for qs in fresh.values()]
    R[name] = {}
    for s in ("dev", "devval"):
        q = qset(s)
        R[name][s] = metric.sensitivity_at_fpr(run(q["queries"]), q["queries"], q, Ls, th)
    print(f"{name}: thresholds {np.round(th, 2)} | realised FPR on fresh nulls 30/50/100/200: " + " ".join(f"{x:.4f}" for x in fpr) + f" (mean {np.mean(fpr):.4f}) | sens dev {R[name]['dev'].mean():.4f} devval {R[name]['devval'].mean():.4f}", flush=True)
for s in ("dev", "devval"):
    compare(R["v7"][s], R["v3"][s], f"v7 vs v3, 20,000-query calibration [{s}]")
