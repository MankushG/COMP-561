"""Error analysis for a named searcher config on dev: categories x causes."""
import sys, numpy as np
from common import load, make_searcher, SEEDINGS
from loop_common import psearcher, error_categories, qset

def analyse(name, run):
    seq, conf = load()
    qs = qset("dev")
    cat, hits = error_categories(name, run)
    names = {0: "correct & significant", 1: "correct top hit, below 1%-FPR threshold", 2: "true locus found but outranked", 3: "true locus not among hits"}
    mc = np.array([conf[s:e].mean() for s, e in zip(qs["start"], qs["end"])])
    lowq = mc < np.quantile(mc, 0.25)
    print(f"{name}: n={len(cat)}")
    for c in range(4):
        w = cat == c
        print(f"  {w.sum():4d} ({w.mean():.3f}) {names[c]:44s} | 30bp {int((w & (qs['length'] == 30)).sum()):3d}  50bp {int((w & (qs['length'] == 50)).sum()):3d}  >=100bp {int((w & (qs['length'] >= 100)).sum()):3d}"
              f" | mu=.2 {int((w & (qs['mu'] == 0.2)).sum()):3d}  mu=.1 {int((w & (qs['mu'] == 0.1)).sum()):3d}  mu<=.05 {int((w & (qs['mu'] <= 0.05)).sum()):3d} | indel {int((w & (qs['indel'] > 0)).sum()):3d} | low-conf quartile {int((w & lowq).sum()):3d}")
    return cat, hits

if __name__ == "__main__":
    se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"])
    analyse("v2 glocal", psearcher(se))
