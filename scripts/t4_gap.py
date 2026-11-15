"""Does a stiffer gap-open cost in the glocal re-ranking sharpen significance (chance alignments use gaps too)?"""
import numpy as np
from common import make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, compare, breakdown, qset
base = np.load(RES / "loop" / "v3_glocal+margin__dev.npz")["sens"]
q = qset("dev")
for go in (5.0, 12.0, 16.0, 24.0):
    se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
    se.rescore_go = go
    r = evaluate_method(f"v3 glocal gap-open {go:g}", psearcher(se))
    compare(r["dev"], base, f"go={go} vs v3 (8)")
    print(f"   indel-free {r['dev'][q['indel'] == 0].mean():.4f} (v3 {base[q['indel'] == 0].mean():.4f}) | with indels {r['dev'][q['indel'] > 0].mean():.4f} (v3 {base[q['indel'] > 0].mean():.4f})")
