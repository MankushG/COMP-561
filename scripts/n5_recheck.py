"""Rule-5 re-check of N3: the adjusted method's realised FPR on fresh nulls (1.15%) was a little above v3's (0.77%).
Re-calibrate BOTH methods on one larger null set that neither has seen in fitting (devsets/null.npz + 1,500 fresh
shuffled segments per length = 2,500 per length) and recompute sensitivity."""
import numpy as np
from probalign import metric, evaluate as ev
from probalign.combine import NullAdjusted, null_features
from common import load, make_searcher, SEEDINGS, RES
from loop_common import parallel_run, qset, compare

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(424242)
se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
se.search(np.zeros(40, dtype=np.uint8))
z = np.load(RES / "loop" / "n3_v3x_linear_model.npz")
na = NullAdjusted(se, z["Sbar"], z["Svar"], z["coefs"], z["bins"], null_features)
nq = qset("null")
nulls = list(nq["queries"])
lens = list(nq["length"])
for m in (30, 50, 100, 200):
    for s in rng.integers(0, cut - m, 1500):
        nulls.append(rng.permutation(seq[s:s + m]))
        lens.append(m)
res = {}
for name, fn in (("v3", se.search), ("v3 + null-adjust", na.search)):
    run = parallel_run(fn)
    nh = run(nulls)
    tops = {}
    for h, m in zip(nh, lens):
        tops.setdefault(int(m), []).append(h["score"].max() if len(h) else -np.inf)
    Ls, th = metric.calibrate_thresholds(tops, 0.01)
    res[name] = {}
    for s in ("dev", "devval"):
        q = qset(s)
        res[name][s] = metric.sensitivity_at_fpr(run(q["queries"]), q["queries"], q, Ls, th)
        print(f"{name:18s} [{s}] sens@1%FPR (10,000-query null) = {res[name][s].mean():.4f}", flush=True)
for s in ("dev", "devval"):
    compare(res["v3 + null-adjust"][s], res["v3"][s], f"null-adjust vs v3, common large null [{s}]")
