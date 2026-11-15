"""Compare glocal, local, and hybrid scoring on standard and chimeric queries."""
import numpy as np
import v6
from probalign import metric, simulate, evaluate as ev
from common import load, RES
from loop_common import evaluate_method, parallel_run, compare, qset, _sets

seq, conf = load()
cut = int(0.8 * len(seq))
G = v6.build("marginal", margin=0.0, prune=0.3)
Lc = v6.build("marginal", margin=0.0, rescore=None)
def thr(name):
    z = np.load(RES / "loop" / f"{name}__null.npz")
    return z["Ls"], z["th"]
TG, TL = thr("v7-fast_[old_sim]"), thr("abl7_[old_sim]_-_glocal_re-rank_(local_scores)")
def hybrid(q):
    a, b = G.search(q), Lc.search(q)
    best = None
    for h, T in ((a, TG), (b, TL)):
        if len(h) == 0:
            continue
        h = h[:1].copy()
        h["score"] -= metric.threshold_for(len(q), *T)
        if best is None or h["score"][0] > best["score"][0]:
            best = h
    return best if best is not None else np.zeros(0, dtype=ev.HIT_DTYPE)
# chimeric sets (dev region, new seed): homologous part 35 or 70 bp at mu = 0.1, random flank on one side
for frac in (0.3, 0.5):
    rng = np.random.default_rng(int(1000 * frac) + 5)
    parts = [simulate.simulate_queries(seq, conf, 400, L, rng, region=(0, cut), mu=0.1) for L in (35, 70)]
    q0 = {"queries": sum((x["queries"] for x in parts), []), **{k: np.concatenate([x[k] for x in parts]) for k in ("start", "end", "strand")}}
    qc = []
    for q in q0["queries"]:
        fl = rng.integers(0, 4, int(round(frac * len(q) / (1 - frac)))).astype(np.uint8)
        qc.append(np.concatenate([fl, q]) if rng.random() < 0.5 else np.concatenate([q, fl]))
    q0["queries"] = qc
    q0["length"] = np.array([len(x) for x in qc])
    q0["mu"] = np.full(len(qc), 0.1)
    _sets[f"chim{int(frac * 100)}"] = q0
sets = ("dev", "devval", "chim30", "chim50")
R = {"v7 (glocal)": evaluate_method("v7-fast [old sim]", parallel_run(G.search), sets),
     "local statistic": evaluate_method("abl7 [old sim] - glocal re-rank (local scores)", parallel_run(Lc.search), sets),
     "hybrid": evaluate_method("n17 hybrid glocal/local", parallel_run(hybrid), sets)}
for s in sets:
    compare(R["hybrid"][s], R["v7 (glocal)"][s], f"hybrid vs v7 [{s}]")
    compare(R["hybrid"][s], R["local statistic"][s], f"hybrid vs local [{s}]")
