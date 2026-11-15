"""Close the search gap that re-opened under v5 (oracle 0.9365 vs v5 0.927 on dev): more sensitive candidate
generation for short queries only (<= 70 bp), with margin + refitted null adjustment. Old simulator, dev + devval."""
import numpy as np
from probalign.combine import LengthAdaptive, NullAdjusted, null_features
from common import load, make_searcher, get_pssm, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(9090)
def mk(k, tu=20.0, mg=30, ecut=100.0, top=10):
    se = make_searcher("marginal", 0.1, evalue=ecut, rescore="glocal", margin_w=0.5, t_ungapped=tu, max_gapped=mg, pattern=k, g=1)
    se.rescore_top = top
    se.search(np.zeros(40, dtype=np.uint8))
    return se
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
long7 = mk(7)
CFG = {"n8 k6<=70 relaxed (tu14 mg60 e1e3 top20)": [(70, mk(6, 14.0, 60, 1e3, 20)), (10 ** 9, long7)],
       "n8 k5<=40,k6<=70 relaxed": [(40, mk(5, 14.0, 60, 1e3, 20)), (70, mk(6, 14.0, 60, 1e3, 20)), (10 ** 9, long7)],
       "n8 k6<=70 very relaxed (tu10 mg150 e1e4 top30)": [(70, mk(6, 10.0, 150, 1e4, 30)), (10 ** 9, long7)]}
for name, table in CFG.items():
    la = LengthAdaptive(table)
    coefs = fit(parallel_run(la.search))
    np.savez(RES / "loop" / (name.replace(" ", "_") + "_model.npz"), coefs=coefs, bins=bins, Sbar=Sbar, Svar=Svar)
    r = evaluate_method(name + " + null-adjust", parallel_run(NullAdjusted(la, Sbar, Svar, coefs, bins).search), ("dev", "devval"))
    for s in ("dev", "devval"):
        compare(r[s], v5[s], f"vs v5 [{s}]")
    print("  ", breakdown(r["dev"]))
