"""Analyze pipeline accuracy and failure modes against oracle and BLAST."""
import numpy as np
from probalign import evaluate as ev
from probalign.index import build_index
from common import load, dev, RES, save, SEEDINGS, seed_eval, subset

seq, conf = load()
d = dev()
D = RES / "e4" / "mu0.1_n60"
def P(name):
    return np.load(D / (name.replace(" / ", "__") + ".npz"))
main = P("adapt-k7 / marginal")
idx = main["idx"]
qs = subset(d, idx)
oracle = np.load(RES / "e2" / "marginal_mu0.1_go8_ge1.5.npz")
assert (oracle["idx"] == idx).all()
blast = {t: np.load(RES / "dev" / f"blast_{t}.npz") for t in ("blastn-w7", "blastn-short", "blastn")}
mc = np.array([conf[s:e].mean() for s, e in zip(qs["start"], qs["end"])])
out = {}
print(f"n={len(idx)}; oracle top1={oracle['top1'].mean():.4f}; BLAST-w7 top1={blast['blastn-w7']['top1'][idx].mean():.4f}")
# rule 5: a heuristic must not beat its own oracle (beyond ties)
for name in ("adapt-k7 / marginal", "fam-w9 / marginal"):
    p = P(name)
    better = (p["top1"] > oracle["top1"] + 1e-9)
    hs = np.nan_to_num(p["true_score"], nan=-1)
    os_ = np.nan_to_num(oracle["true_score"], nan=-1)
    print(f"{name}: queries where pipeline top1 > oracle top1: {better.sum()}; where pipeline true-hit score > oracle's + 0.01: {(hs > os_ + 0.01).sum()}")
    out[name + " beats oracle"] = int(better.sum())
print("paired McNemar on top1 (A-only / B-only / p):")
pairs = [("adapt-k7 / marginal", "BLAST blastn-w7"), ("fam-w9 / marginal", "BLAST blastn-w7"), ("adapt-k7 / marginal", "ml-k7 / marginal"),
         ("adapt-k7 / marginal", "ml-k7 / ml"), ("ml-k7 / marginal", "ml-k7 / ml"), ("fam-w9 / marginal", "fam-w9 / ml"),
         ("fam-w9 / marginal", "ml-k9 / marginal"), ("fam-w11 / marginal", "ml-k11 / marginal"), ("fam-w9+words / marginal", "fam-w9 / marginal"),
         ("ml-k7 / ml", "BLAST blastn-w7")]
def get(n):
    return blast[n.split()[1]]["top1"][idx] if n.startswith("BLAST") else P(n)["top1"]
for a, b in pairs:
    r = ev.mcnemar(get(a), get(b))
    out[f"{a} vs {b}"] = r
    print(f"  {a:26s} ({get(a).mean():.4f}) vs {b:22s} ({get(b).mean():.4f}): {r[0]:3d} / {r[1]:3d}  p={r[2]:.3g}")
qq = np.quantile(mc, [0, .25, .5, .75, 1])
print("top1 by quartile of origin confidence: range | oracle | adapt-k7/marg | ml-k7/ml | fam-w9/marg | ml-k9/marg | BLAST-w7")
out["by_conf"] = []
for i in range(4):
    w = (mc >= qq[i]) & ((mc < qq[i + 1]) | (i == 3))
    row = [float(qq[i]), float(qq[i + 1])] + [float(x[w].mean()) for x in (oracle["top1"], main["top1"], P("ml-k7 / ml")["top1"], P("fam-w9 / marginal")["top1"], P("ml-k9 / marginal")["top1"], blast["blastn-w7"]["top1"][idx])]
    out["by_conf"].append(row)
    print("  %.3f-%.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f" % tuple(row))
# E7 failure categories for the two main configs
for name, sd in (("adapt-k7 / marginal", "adapt-k7"), ("fam-w9 / marginal", "fam-w9")):
    p = P(name)
    miss = p["top1"] < 0.5
    seeded, _ = seed_eval(build_index(seq, conf, **SEEDINGS[sd]), qs, [])
    reported = ~np.isnan(p["true_score"])
    o_rep = ~np.isnan(oracle["true_score"])
    o_ok = oracle["top1"] >= 0.5
    cats = {"not seeded, oracle also fails": int((miss & ~seeded & ~o_ok).sum()),
            "not seeded, oracle succeeds (seeding loss)": int((miss & ~seeded & o_ok).sum()),
            "seeded, true hit not reported, oracle reports it (extension loss)": int((miss & seeded & ~reported & o_rep).sum()),
            "seeded, true hit below E<=10 for oracle too (signal lost)": int((miss & seeded & ~reported & ~o_rep).sum()),
            "true hit reported but outscored (ambiguity/repeat)": int((miss & reported).sum())}
    out[name + " misses"] = cats
    print(f"{name}: {miss.sum()} misses of {len(miss)}")
    [print(f"   {v:4d}  {k}") for k, v in cats.items()]
    L = qs["length"][miss]
    M = qs["mu"][miss]
    print("   misses by length:", {int(x): int((L == x).sum()) for x in np.unique(qs['length'])}, "by mu:", {float(x): int((M == x).sum()) for x in np.unique(qs['mu'])})
save("e4/analysis.json", out)
