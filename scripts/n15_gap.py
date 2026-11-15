"""Remaining losses of v7 are in queries with indels (indel-free cells are at the bound). Does a gap-open cost
closer to the simulator's indel process (first gap base ~7.2 bits -> open 5.5 + extend 1.7) help in the glocal stage?"""
import numpy as np
import v6
from probalign.combine import NullAdjusted
from common import RES
from loop_common import evaluate_method, parallel_run, compare, qset
v7 = {s: np.load(RES / "loop" / f"v7-fast_[old_sim]__{s}.npz")["sens"] for s in ("dev", "devval")}
for go in (4.0, 5.5, 6.5):
    base = v6.base_searcher("marginal", margin=0.0, prune=0.3)
    for _, se in base.table:
        se.rescore_go = go
    Sbar, Svar, coefs = v6.fit_null(base, "marginal", f"v7|rescore_go={go}")
    r = evaluate_method(f"n15 v7 glocal gap-open {go:g}", parallel_run(NullAdjusted(base, Sbar, Svar, coefs, v6.BINS).search), ("dev", "devval"))
    for s in ("dev", "devval"):
        q = qset(s)
        compare(r[s], v7[s], f"gap-open {go} vs v7 (8) [{s}]")
        print(f"      with indels: {r[s][q['indel'] > 0].mean():.4f} (v7 {v7[s][q['indel'] > 0].mean():.4f}) | indel-free: {r[s][q['indel'] == 0].mean():.4f} (v7 {v7[s][q['indel'] == 0].mean():.4f})")
