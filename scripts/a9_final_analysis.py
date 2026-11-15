"""Post-hoc analysis of the held-out results (no tuning follows). Reads results/final/."""
import json
import numpy as np
from probalign import evaluate as ev, simulate
from common import RES, ROOT, load, save, cell_table, fmt_table

F = RES / "final"
seq, conf = load()
qs = simulate.load_queryset(ROOT / "heldout" / "test.npz")
N = {"pBLAST-sensitive": "pBLAST-sensitive", "pBLAST-fast": "pBLAST-fast", "variant mu_s=0.2": "pBLAST-sensitive_mu_s0.2",
     "control ml-k7/ml": "control_ml-k7_ml_scoring", "oracle marginal": "oracle_exhaustive_marginal", "oracle ml": "oracle_exhaustive_ml",
     "BLAST-w7": "BLAST_blastn-w7", "BLAST-short": "BLAST_blastn-short", "BLAST-w11": "BLAST_blastn", "megablast": "BLAST_megablast"}
T = {k: np.load(F / f"{v}.npz") for k, v in N.items()}
top = {k: v["top1"] for k, v in T.items()}
out = {"top1": {k: float(v.mean()) for k, v in top.items()}}
print("held-out n =", len(qs["queries"]))
for k in ("pBLAST-sensitive", "BLAST-w7", "oracle marginal"):
    print(fmt_table(cell_table(top[k], qs), f"{k}: top1 by length x mu"))
print("indel effect (top1 at indel 0 / 0.02):", {k: (round(float(top[k][qs['indel'] == 0].mean()), 4), round(float(top[k][qs['indel'] > 0].mean()), 4)) for k in ("pBLAST-sensitive", "BLAST-w7", "oracle marginal")})
print("paired McNemar (A-only / B-only / p):")
out["mcnemar"] = {}
for a, b in (("pBLAST-sensitive", "BLAST-w7"), ("pBLAST-fast", "BLAST-w7"), ("pBLAST-sensitive", "control ml-k7/ml"), ("control ml-k7/ml", "BLAST-w7"),
             ("oracle marginal", "oracle ml"), ("oracle marginal", "pBLAST-sensitive"), ("variant mu_s=0.2", "pBLAST-sensitive")):
    r = ev.mcnemar(top[a], top[b])
    out["mcnemar"][f"{a} vs {b}"] = r
    print(f"  {a:18s} ({top[a].mean():.4f}) vs {b:18s} ({top[b].mean():.4f}): {r[0]:4d} / {r[1]:4d}  p={r[2]:.3g}")
mc = np.array([conf[s:e].mean() for s, e in zip(qs["start"], qs["end"])])
qq = np.quantile(mc, [0, .25, .5, .75, 1])
print("by origin-confidence quartile: range | " + " | ".join(("oracle marginal", "pBLAST-sensitive", "control ml-k7/ml", "BLAST-w7")))
out["by_conf"] = []
for i in range(4):
    w = (mc >= qq[i]) & ((mc < qq[i + 1]) | (i == 3))
    row = [float(qq[i]), float(qq[i + 1])] + [float(top[k][w].mean()) for k in ("oracle marginal", "pBLAST-sensitive", "control ml-k7/ml", "BLAST-w7")]
    out["by_conf"].append(row)
    print("  %.3f-%.3f | %.4f | %.4f | %.4f | %.4f" % tuple(row))
p = T["pBLAST-sensitive"]
post = p["top_posterior"]
ok = p["top1"] >= 0.5
has = p["n_hits"] > 0
print("posterior calibration (held-out): bin | n | mean posterior | fraction correct")
out["posterior"] = []
for a, b in zip([0, .1, .3, .5, .7, .9, .99, .999], [.1, .3, .5, .7, .9, .99, .999, 1.0001]):
    w = has & (post >= a) & (post < b)
    if w.sum():
        out["posterior"].append((a, b, int(w.sum()), float(post[w].mean()), float(ok[w].mean())))
        print(f"  [{a:.3f},{b:.3f}) | {w.sum():5d} | {post[w].mean():.3f} | {ok[w].mean():.3f}")
o = T["oracle marginal"]
miss = p["top1"] < 0.5
rep = ~np.isnan(p["true_score"])
orep = ~np.isnan(o["true_score"])
ook = o["top1"] >= 0.5
cats = {"oracle also wrong": int((miss & ~ook).sum()), "oracle right, pipeline did not report the locus (seed/extension loss)": int((miss & ook & ~rep).sum()),
        "oracle right, pipeline reported the locus but ranked another first": int((miss & ook & rep).sum())}
out["misses"] = cats
print(f"pBLAST-sensitive misses: {miss.sum()}:", cats)
print("pipeline right & oracle wrong:", int((p["top1"] > o["top1"] + 1e-9).sum()), "| pipeline true score > oracle true score:", int((np.nan_to_num(p["true_score"], nan=-1) > np.nan_to_num(o["true_score"], nan=-1) + 0.01).sum()))
dev_sum = json.loads((RES / "dev" / "blast_summary.json").read_text())
print("dev vs held-out, BLAST-w7 top1 (full sets):", round(dev_sum["blastn-w7"]["top1"], 4), "vs", round(float(top["BLAST-w7"].mean()), 4),
      "| mean origin confidence held-out:", round(float(mc.mean()), 4), "| genome-wide dev region:", round(float(conf[:int(.8 * len(conf))].mean()), 4), "held-out region:", round(float(conf[int(.8 * len(conf)):].mean()), 4))
save("final/analysis.json", out)
