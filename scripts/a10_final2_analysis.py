"""Analyze heldout2 evaluation results."""
import numpy as np
from probalign import evaluate as ev, simulate
from common import RES, ROOT, load, save, cell_table, fmt_table

F = RES / "final2"
seq, conf = load()
qs = simulate.load_queryset(ROOT / "heldout2" / "test.npz")
N = {"v2": "v2_pBLAST-map", "v1": "v1_pBLAST-sensitive", "v2 - marginal": "v2_without_marginal_scores", "v2 - wildcard": "v2_without_adaptive_wildcard",
     "control": "control_ml-k7_ml_scoring_local", "oracle local": "oracle_exhaustive_marginal_local", "BLAST-w7": "BLAST_blastn-w7",
     "BLAST-short": "BLAST_blastn-short", "BLAST-w11": "BLAST_blastn", "megablast": "BLAST_megablast"}
T = {k: np.load(F / f"{v}.npz") for k, v in N.items()}
top = {k: v["top1"] for k, v in T.items()}
out = {"top1": {k: float(v.mean()) for k, v in top.items()}, "ci": {k: ev.wilson_ci(v.sum(), len(v)) for k, v in top.items()}}
print("held-out-2 n =", len(qs["queries"]))
for k in top:
    print(f"  {k:14s} top1={top[k].mean():.4f} [{out['ci'][k][0]:.4f},{out['ci'][k][1]:.4f}]")
for k in ("v2", "BLAST-w7"):
    print(fmt_table(cell_table(top[k], qs), f"{k}: top1 by length x mu"))
print("indel 0 / 0.02:", {k: (round(float(top[k][qs['indel'] == 0].mean()), 4), round(float(top[k][qs['indel'] > 0].mean()), 4)) for k in ("v2", "v1", "BLAST-w7")})
print("paired McNemar (A-only / B-only / p):")
out["mcnemar"] = {}
for a, b in (("v2", "BLAST-w7"), ("v2", "v1"), ("v2", "v2 - marginal"), ("v2", "v2 - wildcard"), ("v2", "control"), ("v1", "BLAST-w7"), ("control", "BLAST-w7"), ("v2", "oracle local"), ("v1", "oracle local")):
    r = ev.mcnemar(top[a], top[b])
    out["mcnemar"][f"{a} vs {b}"] = r
    print(f"  {a:8s} ({top[a].mean():.4f}) vs {b:14s} ({top[b].mean():.4f}): {r[0]:4d} / {r[1]:4d}  p={r[2]:.3g}")
mc = np.array([conf[s:e].mean() for s, e in zip(qs["start"], qs["end"])])
qq = np.quantile(mc, [0, .25, .5, .75, 1])
keys = ("v2", "v1", "v2 - marginal", "v2 - wildcard", "control", "BLAST-w7")
print("by origin-confidence quartile: range | " + " | ".join(keys))
out["by_conf"] = []
for i in range(4):
    w = (mc >= qq[i]) & ((mc < qq[i + 1]) | (i == 3))
    row = [float(qq[i]), float(qq[i + 1])] + [float(top[k][w].mean()) for k in keys]
    out["by_conf"].append(row)
    print("  %.3f-%.3f | " % tuple(row[:2]) + " | ".join(f"{x:.4f}" for x in row[2:]))
p = T["v2"]
post = p["top_posterior"]
ok = p["top1"] >= 0.5
has = p["n_hits"] > 0
print("v2 posterior calibration: bin | n | mean posterior | fraction correct")
out["posterior"] = []
for a, b in zip([0, .1, .3, .5, .7, .9, .99], [.1, .3, .5, .7, .9, .99, 1.0001]):
    w = has & (post >= a) & (post < b)
    if w.sum():
        out["posterior"].append((a, b, int(w.sum()), float(post[w].mean()), float(ok[w].mean())))
        print(f"  [{a:.2f},{b:.2f}) | {w.sum():5d} | {post[w].mean():.3f} | {ok[w].mean():.3f}")
print("v2 right & local oracle wrong:", int((top["v2"] > top["oracle local"] + 1e-9).sum()), "| v1 right & oracle wrong:", int((top["v1"] > top["oracle local"] + 1e-9).sum()))
print("mean origin confidence:", round(float(mc.mean()), 4))
save("final2/analysis.json", out)
