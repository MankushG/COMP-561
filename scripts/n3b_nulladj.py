"""N3 continued: (a) richer predictor; (b) apply to v4 (evolutionary scorer) on the realistic simulator.
usage: n3b_nulladj.py SCHEME TAG SET1 SET2 ..."""
import sys, numpy as np
from probalign.combine import NullAdjusted, null_features, null_features2
from common import load, make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown

scheme, tag, sets = sys.argv[1], sys.argv[2], tuple(sys.argv[3:])
seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(9090)
se = make_searcher(scheme, 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
se.search(np.zeros(40, dtype=np.uint8))
Sbar, Svar = se.S.mean(0).astype(float), se.S.var(0).astype(float)
bins = np.array([30.0, 50.0, 100.0, 200.0])
train = {m: [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 2500)] for m in (30, 50, 100, 200)}
tops = {m: parallel_run(se.search)(train[m]) for m in train}
base = evaluate_method(f"{tag} base", parallel_run(se.search), sets)
for fname, ff in (("linear", null_features), ("rich", null_features2)):
    coefs = []
    for m in train:
        X = np.array([ff(q, Sbar, Svar) for q, h in zip(train[m], tops[m]) if len(h)])
        y = np.array([h["score"][0] for h in tops[m] if len(h)])
        A = X.T @ X + 1e-3 * np.eye(X.shape[1])
        w = np.linalg.solve(A, X.T @ y)
        coefs.append(w)
        print(f"  {fname} m={m}: R2 = {1 - (y - X @ w).var() / y.var():.3f}")
    na = NullAdjusted(se, Sbar, Svar, np.array(coefs), bins, ff)
    np.savez(RES / "loop" / f"n3_{tag}_{fname}_model.npz", coefs=np.array(coefs), bins=bins, Sbar=Sbar, Svar=Svar)
    r = evaluate_method(f"{tag} + null-adjust ({fname})", parallel_run(na.search), sets)
    for s in sets:
        compare(r[s], base[s], f"{fname} null-adjust vs base [{s}]")
    print("  ", breakdown(r[sets[0]], sets[0]))
