"""Analyze scoring scheme comparisons stratified by genome confidence."""
import numpy as np
from probalign import evaluate as ev
from common import load, dev, RES, save

seq, conf = load()
d = dev()
def L(tag):
    return np.load(RES / "e2" / f"{tag}.npz")
base = L("marginal_mu0.1_go8_ge1.5")
idx = base["idx"]
mc = np.array([conf[s:e].mean() for s, e in zip(d["start"][idx], d["end"][idx])])
length, mu = d["length"][idx], d["mu"][idx]
blast = np.load(RES / "dev" / "blast_blastn-w7.npz")["top1"][idx]
out = {}
print(f"n={len(idx)}  BLAST w7 on the same queries: top1={blast.mean():.4f}")
for mu_s in (0.05, 0.1, 0.2):
    m = L(f"marginal_mu{mu_s:g}_go8_ge1.5")["top1"]
    l = L(f"ml_mu{mu_s:g}_go8_ge1.5")["top1"]
    x = L(f"expected_mu{mu_s:g}_go8_ge1.5")["top1"]
    a, b, p = ev.mcnemar(m, l)
    a2, b2, p2 = ev.mcnemar(m, x)
    a3, b3, p3 = ev.mcnemar(m, blast)
    out[mu_s] = dict(marginal=m.mean(), ml=l.mean(), expected=x.mean(), mcnemar_vs_ml=(a, b, p), mcnemar_vs_expected=(a2, b2, p2), mcnemar_vs_blast=(a3, b3, p3))
    print(f"mu_s={mu_s}: marginal {m.mean():.4f} | ml {l.mean():.4f} (marginal-only {a}, ml-only {b}, p={p:.3g}) | "
          f"expected {x.mean():.4f} ({a2}/{b2}, p={p2:.3g}) | vs BLAST-w7 ({a3}/{b3}, p={p3:.3g})")
m = base["top1"]
l = L("ml_mu0.1_go8_ge1.5")["top1"]
x = L("expected_mu0.1_go8_ge1.5")["top1"]
qs = np.quantile(mc, [0, .25, .5, .75, 1])
out["by_conf"] = []
print("top1 by quartile of mean origin confidence (mu_s=0.1): conf range | n | marginal | ml | expected | blast-w7")
for i in range(4):
    w = (mc >= qs[i]) & ((mc < qs[i + 1]) | (i == 3))
    row = (float(qs[i]), float(qs[i + 1]), int(w.sum()), float(m[w].mean()), float(l[w].mean()), float(x[w].mean()), float(blast[w].mean()))
    out["by_conf"].append(row)
    print("  %.3f-%.3f | %d | %.3f | %.3f | %.3f | %.3f" % row)
hard = (length <= 50) & (mu >= 0.1)
print(f"hard cells (len<=50, mu>=0.1; n={hard.sum()}): marginal {m[hard].mean():.3f} ml {l[hard].mean():.3f} expected {x[hard].mean():.3f} blast {blast[hard].mean():.3f}")
# why does the oracle miss? true hit absent (below E<=10) vs outscored
ts = base["true_score"]
miss = m < 0.5
print(f"oracle(marginal) misses: {miss.sum()}  of which true locus not reported at E<=10: {np.isnan(ts[miss]).sum()}, outscored by another locus: {(~np.isnan(ts[miss])).sum()}")
out["miss"] = dict(total=int(miss.sum()), not_reported=int(np.isnan(ts[miss]).sum()))
save("e2/analysis.json", out)
