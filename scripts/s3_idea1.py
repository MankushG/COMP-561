"""Idea 1: relax candidate generation (lower ungapped trigger, more gapped alignments, looser local E cut,
re-rank more hits) and let glocal re-ranking + the FPR threshold do the filtering."""
import numpy as np
from common import make_searcher, SEEDINGS
from loop_common import evaluate_method, psearcher, compare, breakdown

base = np.load("../results/loop/v2_glocal__dev.npz")["sens"]
for tu, mg, ecut, top in ((16, 60, 1e3, 20), (12, 100, 1e4, 30), (10, 200, 1e5, 50), (20, 30, 1e4, 30), (12, 100, 100.0, 10)):
    se = make_searcher("marginal", 0.1, evalue=ecut, rescore="glocal", t_ungapped=float(tu), max_gapped=mg, **SEEDINGS["adapt-k7"])
    se.rescore_top = top
    r = evaluate_method(f"i1 tu{tu} mg{mg} e{ecut:g} top{top}", psearcher(se))
    compare(r["dev"], base, "vs v2")
