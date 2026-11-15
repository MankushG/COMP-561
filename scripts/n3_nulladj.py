"""composition-aware null. Fit on fresh null queries a linear model predicting the chance-maximum score
from the query's composition (exact per-locus mean/sd of its score, entropies, homopolymer run, GC); subtract the
prediction from the best hit's score; calibrate the 1%-FPR threshold as usual on devsets/null.npz."""
import numpy as np
from probalign.combine import NullAdjusted, null_features
from common import load, make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, parallel_run, compare, breakdown

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(9090)
se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
se.search(np.zeros(40, dtype=np.uint8))
Sbar, Svar = se.S.mean(0).astype(float), se.S.var(0).astype(float)
bins = np.array([30.0, 50.0, 100.0, 200.0])
coefs = []
for m in (30, 50, 100, 200):
    tn = [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 2500)]
    hits = parallel_run(se.search)(tn)
    X = np.array([null_features(q, Sbar, Svar) for q, h in zip(tn, hits) if len(h)])
    y = np.array([h["score"][0] for h in hits if len(h)])
    w = np.linalg.lstsq(X, y, rcond=None)[0]
    coefs.append(w)
    print(f"m={m}: null top score sd {y.std():.2f} -> residual sd {(y - X @ w).std():.2f} (R2 = {1 - (y - X @ w).var() / y.var():.3f})  coefs {np.round(w, 2)}", flush=True)
na = NullAdjusted(se, Sbar, Svar, np.array(coefs), bins)
np.savez(RES / "loop" / "n3_model.npz", coefs=np.array(coefs), bins=bins, Sbar=Sbar, Svar=Svar)
r = evaluate_method("n3 v3 + composition-aware null", parallel_run(na.search), ("dev", "devval"))
for s in ("dev", "devval"):
    compare(r[s], np.load(RES / "loop" / f"v3_glocal+margin__{s}.npz")["sens"], f"N3 vs v3 [{s}]")
print(breakdown(r["dev"]))
