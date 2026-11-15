"""Fit edge-corrected Gumbel statistics across query lengths."""
import json
import numpy as np
from scipy.optimize import minimize
from probalign import stats
from common import get_pssm, load, save, RES

LENS = (30, 50, 100, 200, 400, 1000)
n = 2 * len(load()[0])
out = {}
for tag, go, ge in (("ungapped", 1000.0, 1000.0), ("gapped8_1.5", 8.0, 1.5)):
    f = RES / "stats" / f"e1b_{tag}.json"
    if f.exists():
        mx = {int(k): np.array(v) for k, v in json.loads(f.read_text()).items()}
    else:
        mx = stats.null_maxima(get_pssm("marginal", 0.05), go, ge, LENS, 300, np.random.default_rng(777))
        f.write_text(json.dumps({str(k): v.tolist() for k, v in mx.items()}))
    ms = np.concatenate([np.full(len(v), m, dtype=float) for m, v in mx.items()])
    xs = np.concatenate(list(mx.values()))

    def nll(lam, lnK, beta):
        z = lnK + np.log(np.maximum(ms - beta, 1.0) * n) - lam * xs
        return -(np.log(lam) + z - np.exp(z)).sum()

    fits = {}
    r = minimize(lambda t: nll(np.exp(t[0]), t[1], 0.0), [np.log(0.6), -3], method="Nelder-Mead")
    fits["A"] = (np.exp(r.x[0]), np.exp(r.x[1]), 0.0, r.fun)
    best = None
    for b0 in (5.0, 12.0, 20.0):
        r = minimize(lambda t: nll(np.exp(t[0]), t[1], t[2]), [np.log(0.65), -2, b0], method="Nelder-Mead", options={"maxiter": 4000})
        if best is None or r.fun < best.fun:
            best = r
    fits["B"] = (np.exp(best.x[0]), np.exp(best.x[1]), best.x[2], best.fun)
    best = None
    for b0 in (5.0, 12.0, 20.0):
        r = minimize(lambda t: nll(np.log(2), t[0], t[1]), [-1, b0], method="Nelder-Mead", options={"maxiter": 4000})
        if best is None or r.fun < best.fun:
            best = r
    fits["C"] = (np.log(2), np.exp(best.x[0]), best.x[1], best.fun)
    print(f"--- {tag}")
    for m, v in mx.items():
        l1, k1 = stats.fit_gumbel({m: v}, n)
        print(f"  m={m:5d} mean={v.mean():.2f} sd={v.std():.2f} per-m lambda={l1:.3f}")
    for name, (lam, K, beta, fun) in fits.items():
        print(f"  model {name}: lambda={lam:.3f} K={K:.4f} beta={beta:.1f}  NLL={fun:.1f}")
        # calibration: fraction of null queries with E <= e (should be 1 - exp(-e))
        E = K * np.maximum(ms - beta, 1.0) * n * np.exp(-lam * xs)
        print("     P(E<=e) obs/exp by m: " + "; ".join(
            f"m={m}: " + ",".join(f"{(E[ms == m] <= e).mean():.2f}/{1 - np.exp(-e):.2f}" for e in (0.1, 1.0)) for m in LENS))
    out[tag] = {k: list(map(float, v)) for k, v in fits.items()}
save("e1b_edge.json", out)
