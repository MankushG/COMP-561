"""Idea 6: candidate generation revisited under the margin statistic: relaxed thresholds and/or
length-adaptive seed size (k=5 for <=40 bp, k=6 for <=70 bp, k=7 otherwise; all with one adaptive wildcard)."""
import numpy as np
from probalign.combine import LengthAdaptive
from common import make_searcher, RES
from loop_common import evaluate_method, psearcher, parallel_run, compare, breakdown

base = np.load(RES / "loop" / "v3_glocal+margin__dev.npz")["sens"]
def mk(k, tu=20.0, mg=30, ecut=100.0, top=10):
    se = make_searcher("marginal", 0.1, evalue=ecut, rescore="glocal", margin_w=0.5, t_ungapped=tu, max_gapped=mg, pattern=k, g=1)
    se.rescore_top = top
    se.search(np.zeros(40, dtype=np.uint8))
    return se
cfgs = {"i6 relaxed tu14 mg60 e1e3 top20": mk(7, 14.0, 60, 1e3, 20).search,
        "i6 length-adaptive k5/6/7": LengthAdaptive([(40, mk(5)), (70, mk(6)), (10 ** 9, mk(7))]).search,
        "i6 length-adaptive k5/6/7 + relaxed short": LengthAdaptive([(40, mk(5, 14.0, 60, 1e3, 20)), (70, mk(6, 14.0, 60, 1e3, 20)), (10 ** 9, mk(7))]).search,
        "i6 length-adaptive k6/7": LengthAdaptive([(70, mk(6)), (10 ** 9, mk(7))]).search}
for n, fn in cfgs.items():
    r = evaluate_method(n, parallel_run(fn))
    compare(r["dev"], base, "vs v3")
    print("  ", breakdown(r["dev"]))
