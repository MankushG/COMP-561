"""Ceiling check: EXHAUSTIVE glocal search (every genome position, both strands) with the same margin statistic
(w = 0.5, cap 15), calibrated at 1% FPR on the same null set. How far is v3 from the best any seeding could do?"""
import numpy as np
from probalign import sw, evaluate as ev, metric
from probalign.genome import revcomp
from common import get_pssm, RES
from loop_common import qset, compare, breakdown

S = get_pssm("marginal", 0.1)
def run(queries, chunk=400):
    out = []
    for a in range(0, len(queries), chunk):
        qs = queries[a:a + chunk]
        both = []
        for q in qs:
            both += [np.ascontiguousarray(q), revcomp(q)]
        off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
        res = sw.glocal_scan_top2(S, np.concatenate(both), off, 8.0, 1.5)
        for i, q in enumerate(qs):
            f, r = res[2 * i], res[2 * i + 1]
            m = len(q)
            (best, strand, other) = (f, 1, r) if f[0] >= r[0] else (r, -1, f)
            ru = max(best[2], other[0])
            sc = best[0] + 0.5 * min(best[0] - ru, 15.0)
            end = int(best[1]) + 1
            out.append(np.array([(max(0, end - m), end, 0, m, strand, sc, np.nan)], dtype=ev.HIT_DTYPE))
        print(a, flush=True)
    return out
nq = qset("null")
nh = run(nq["queries"])
tops = {}
for h, m in zip(nh, nq["length"]):
    tops.setdefault(int(m), []).append(h["score"][0])
Ls, th = metric.calibrate_thresholds(tops, 0.01)
d = qset("dev")
hits = run(d["queries"])
sens = metric.sensitivity_at_fpr(hits, d["queries"], d, Ls, th)
raw = np.array([p["top1"] for p in ev.evaluate(hits, d)[1]])
np.savez(RES / "loop" / "oracle_glocal_margin__dev.npz", sens=sens, raw=raw, Ls=Ls, th=th)
print(f"exhaustive glocal + margin: sens@1%FPR={sens.mean():.4f} {ev.wilson_ci(sens.sum(), len(sens))} raw top1={raw.mean():.4f} thr={dict(zip(Ls.astype(int).tolist(), np.round(th, 2).tolist()))}")
v3 = np.load(RES / "loop" / "v3_glocal+margin__dev.npz")
compare(sens, v3["sens"], "oracle vs v3 (sens)")
compare(raw, v3["raw"], "oracle vs v3 (raw top1)")
print(breakdown(sens))
print("v3:", breakdown(v3["sens"]))
