"""Idea 7 (Percolator-style learned significance, from proteomics): train a logistic model to separate
correct top hits of real queries from top hits of null queries; use its logit as the significance score.
Train: a dev subsample disjoint from the dev test set + NEW null queries (not devsets/null.npz, which calibrates)."""
import numpy as np
from probalign import rerank, evaluate as ev
from probalign.combine import LearnedSignificance, top_hit_features, FEATURE_NAMES
from common import load, dev, dev_subset, subset, make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown

seq, conf = load()
cut = int(0.8 * len(seq))
v2 = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"])
v2.search(np.zeros(40, dtype=np.uint8))
def feats(q):
    h, info = v2.search(q, return_info=True)
    return None if len(h) == 0 else (top_hit_features(h, info, len(q)), h[0]["gstart"], h[0]["gend"], h[0]["strand"])
tr = subset(dev(), np.setdiff1d(dev_subset(100, seed=1), dev_subset(60)))
rng = np.random.default_rng(555)
tn = [rng.permutation(seq[s:s + m]) for m in (30, 30, 50, 50, 100, 200) for s in rng.integers(0, cut - m, 500)]
ft = parallel_run(feats)(tr["queries"])
fn = parallel_run(feats)(tn)
X, y = [], []
for i, f in enumerate(ft):
    if f is not None:
        X.append(f[0])
        y.append(float(ev.is_correct(f[1], f[2], f[3], tr["start"][i], tr["end"][i], tr["strand"][i])))
npos = len(X)
for f in fn:
    if f is not None:
        X.append(f[0])
        y.append(0.0)
X = np.array(X)
y = np.array(y)
print(f"training: {npos} real top hits ({int(sum(y))} correct), {len(X) - npos} null top hits")
base = np.load(RES / "loop" / "v3_glocal+margin__dev.npz")["sens"]
for name, cols in (("i7 learned: all features", list(range(len(FEATURE_NAMES)))), ("i7 learned: glocal+margin+log_m", [0, 1, 6]),
                   ("i7 learned: no local features", [0, 1, 2, 5, 6, 7, 8])):
    mdl = rerank.fit_logistic(X[:, cols], y, l2=1.0)
    full = {"w": np.zeros(len(FEATURE_NAMES) + 1), "mu": np.zeros(len(FEATURE_NAMES)), "sd": np.ones(len(FEATURE_NAMES))}
    full["w"][cols] = mdl["w"][:-1]
    full["w"][-1] = mdl["w"][-1]
    full["mu"][cols] = mdl["mu"]
    full["sd"][cols] = mdl["sd"]
    r = evaluate_method(name, parallel_run(LearnedSignificance(v2, full).search))
    compare(r["dev"], base, "vs v3")
    print("   weights:", {FEATURE_NAMES[c]: round(float(w), 2) for c, w in zip(cols, mdl["w"])}, breakdown(r["dev"])["30bp"])
    np.savez(RES / "loop" / (name.replace(" ", "_").replace(":", "") + "__model.npz"), **full)
