"""Under v5's statistic more short hits can be significant: does candidate generation matter again?
(a) length-adaptive seeds (k=5 <= 40 bp, k=6 <= 70 bp, else 7) + margin + null adjustment (regression refitted);
(b) exhaustive glocal oracle + margin + null adjustment (ceiling). Old simulator, dev (+ devval for a)."""
import numpy as np
from probalign import sw, metric, evaluate as ev
from probalign.genome import revcomp
from probalign.combine import LengthAdaptive, NullAdjusted, null_features
from common import load, make_searcher, get_pssm, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown, qset

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(9090)
def mk(k):
    se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, pattern=k, g=1)
    se.search(np.zeros(40, dtype=np.uint8))
    return se
la = LengthAdaptive([(40, mk(5)), (70, mk(6)), (10 ** 9, mk(7))])
S = get_pssm("marginal", 0.1)
Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
bins = np.array([30.0, 50.0, 100.0, 200.0])
train = {m: [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 2500)] for m in (30, 50, 100, 200)}
def fit(run):
    coefs = []
    for m in train:
        hits = run(train[m])
        X = np.array([null_features(q, Sbar, Svar) for q, h in zip(train[m], hits) if len(h)])
        y = np.array([h["score"][0] for h in hits if len(h)])
        coefs.append(np.linalg.solve(X.T @ X + 1e-3 * np.eye(X.shape[1]), X.T @ y))
    return np.array(coefs)
v5 = {s: np.load(RES / "loop" / f"v3x_+_null-adjust_(linear)__{s}.npz")["sens"] for s in ("dev", "devval")}
na = NullAdjusted(la, Sbar, Svar, fit(parallel_run(la.search)), bins)
r = evaluate_method("n6 length-adaptive k5/6/7 + margin + null-adjust", parallel_run(na.search), ("dev", "devval"))
for s in ("dev", "devval"):
    compare(r[s], v5[s], f"length-adaptive vs v5(old sim) [{s}]")
print("  ", breakdown(r["dev"]), "\n   v5:", breakdown(v5["dev"]))
# (b) exhaustive oracle with margin and null adjustment
def oracle(queries, chunk=400):
    out = []
    for a in range(0, len(queries), chunk):
        qs = queries[a:a + chunk]
        both = []
        for q in qs:
            both += [np.ascontiguousarray(q), revcomp(q)]
        off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
        res = sw.glocal_scan_top2(S, np.concatenate(both), off, 8.0, 1.5)
        for i, q in enumerate(qs):
            f, rr = res[2 * i], res[2 * i + 1]
            m = len(q)
            (best, strand, other) = (f, 1, rr) if f[0] >= rr[0] else (rr, -1, f)
            sc = best[0] + 0.5 * min(best[0] - max(best[2], other[0]), 15.0)
            end = int(best[1]) + 1
            out.append(np.array([(max(0, end - m), end, 0, m, strand, sc, np.nan)], dtype=ev.HIT_DTYPE))
    return out
coefs = fit(oracle)
def oracle_adj(queries):
    hs = oracle(queries)
    for h, q in zip(hs, queries):
        k = int(np.argmin(np.abs(np.log(bins) - np.log(len(q)))))
        h["score"][0] -= null_features(q, Sbar, Svar) @ coefs[k]
    return hs
ro = evaluate_method("n6 exhaustive glocal + margin + null-adjust", oracle_adj, ("dev",))
compare(ro["dev"], v5["dev"], "oracle(+null-adjust) vs v5 [dev]")
compare(ro["dev"], r["dev"], "oracle vs length-adaptive [dev]")
print("  ", breakdown(ro["dev"]))
