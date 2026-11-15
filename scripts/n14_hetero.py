"""Idea: heteroscedastic null adjustment. Besides the mean of the chance-maximum score, predict its spread from the
same query features and standardise: z = (score - mean_hat(q)) / sd_hat(q). On top of v7 (old sim) and v7 (realistic)."""
import json, numpy as np
import v6
from probalign.combine import null_features
from common import load, get_pssm, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown

seq, conf = load()
cut = int(0.8 * len(seq))
est = json.loads((RES / "t1_estimate.json").read_text())
EVO = f"evo:kappa={round(est['kappa'], 2)},cpg={round(est['cpg_factor'], 2)}"
for tag, scheme, sets in (("old sim", "marginal", ("dev", "devval")), ("realistic sim", EVO, ("dev2", "devval2"))):
    base = v6.base_searcher(scheme, margin=0.0, prune=0.3)
    S = get_pssm(scheme, 0.1)
    Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
    rng = np.random.default_rng(9090)
    cm, cs = [], []
    for m in (30, 50, 100, 200):
        qs = [rng.permutation(seq[s:s + m]) for s in rng.integers(0, cut - m, 2500)]
        hits = parallel_run(base.search)(qs)
        X = np.array([null_features(q, Sbar, Svar) for q, h in zip(qs, hits) if len(h)])
        y = np.array([h["score"][0] for h in hits if len(h)])
        w = np.linalg.solve(X.T @ X + 1e-3 * np.eye(8), X.T @ y)
        r = np.abs(y - X @ w)
        v = np.linalg.solve(X.T @ X + 1e-3 * np.eye(8), X.T @ r)
        cm.append(w)
        cs.append(v)
        print(f"  [{tag}] m={m}: mean|resid| {r.mean():.2f}; predicted spread ranges {np.percentile(X @ v, 5):.2f}..{np.percentile(X @ v, 95):.2f}")
    cm, cs = np.array(cm), np.array(cs)
    def fn(q):
        h = base.search(q)
        if len(h) == 0:
            return h
        k = int(np.argmin(np.abs(np.log(v6.BINS) - np.log(len(q)))))
        f = null_features(q, Sbar, Svar)
        h = h.copy()
        h["score"][0] = (h["score"][0] - f @ cm[k]) / max(f @ cs[k], 0.5)
        h["score"][1:] = -1e9
        return h
    r = evaluate_method(f"n14 v7 + heteroscedastic null [{tag}]", parallel_run(fn), sets)
    for s in sets:
        compare(r[s], np.load(RES / "loop" / f"v7-fast_[{tag.replace(' ', '_')}]__{s}.npz")["sens"], f"heteroscedastic vs v7 [{s}]")
