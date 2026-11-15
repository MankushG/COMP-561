"""Check posterior calibration and robustness to confidence/error misspecification."""
import numpy as np
from probalign import evaluate as ev, simulate, blast
from common import load, dev, RES, save, make_searcher, run_searcher, SEEDINGS

seq, conf = load()
cut = int(0.8 * len(seq))
# E5c: is the top-hit posterior calibrated? (saved by E4, adapt-k7 / marginal)
p = np.load(RES / "e4" / "mu0.1_n60" / "adapt-k7__marginal.npz")
post, ok = p["top_posterior"], p["top1"] >= 0.5
has = p["n_hits"] > 0
edges = [0, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 0.999, 1.0000001]
cal = []
print("E5c posterior calibration (queries with >= 1 hit): bin | n | mean posterior | fraction correct")
for a, b in zip(edges[:-1], edges[1:]):
    w = has & (post >= a) & (post < b)
    if w.sum():
        cal.append((a, b, int(w.sum()), float(post[w].mean()), float(ok[w].mean())))
        print(f"  [{a:.3f},{b:.3f}) | {w.sum():4d} | {post[w].mean():.3f} | {ok[w].mean():.3f}")
# E6
CONDS = {"as modelled": {}, "conf under-stated (true P = c^0.5)": dict(conf_gamma=0.5),
         "conf over-stated (true P = c^2)": dict(conf_gamma=2.0), "errors 80% transitions": dict(ts_frac=0.8)}
ses = {"adapt-k7 / marginal": make_searcher("marginal", 0.1, **SEEDINGS["adapt-k7"]),
       "ml-k7 / ml": make_searcher("ml", 0.1, **SEEDINGS["ml-k7"])}
db = blast.make_db(seq)
rob = {}
for cname, kw in CONDS.items():
    rng = np.random.default_rng(4242)
    parts = [simulate.simulate_queries(seq, conf, 300, L, rng, region=(0, cut), mu=mu, **kw) for L in (30, 50) for mu in (0.1, 0.2)]
    qs = {"queries": sum((x["queries"] for x in parts), []), **{k: np.concatenate([x[k] for x in parts]) for k in ("start", "end", "strand")}}
    res = {}
    for name, se in ses.items():
        hits, _, _ = run_searcher(se, qs["queries"])
        res[name] = np.array([x["top1"] for x in ev.evaluate(hits, qs)[1]])
    res["BLAST blastn-w7"] = np.array([x["top1"] for x in ev.evaluate(blast.run_blast(db, qs["queries"], task="blastn-w7"), qs)[1]])
    a, b, pv = ev.mcnemar(res["adapt-k7 / marginal"], res["ml-k7 / ml"])
    rob[cname] = {k: float(v.mean()) for k, v in res.items()} | {"mcnemar_marginal_vs_ml": (a, b, pv)}
    print(f"{cname:36s} n={len(qs['queries'])}: " + "  ".join(f"{k}={v.mean():.4f}" for k, v in res.items()) + f"  | prob-vs-ml paired {a}/{b} p={pv:.3g}", flush=True)
save("e6_robustness.json", {"posterior_calibration": cal, "robustness": rob})
