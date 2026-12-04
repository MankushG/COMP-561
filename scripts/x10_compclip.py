"""Experiment X10: Complexity-aware soft-clipping C(m, q) = 12 + 4*log2(m/50) + beta * max(0, 2.4 - min_dent_20(q)).
Targets reversed-null FPR (localized repeats trying to clip both ends) WITHOUT penalizing unclipped sim3
low-complexity true hits or normal-complexity chimeric queries."""
import os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
import v6, team_common as tc
from probalign.combine import NullAdjusted, min_window_dent


def mk_compclip(beta=10.0, thr=2.4):
    def clip_fn(q):
        m = len(q)
        base = 12.0 + 4.0 * np.log2(m / 50.0)
        d = min_window_dent(q, 20)
        return base + beta * max(0.0, thr - d)

    def factory(fam):
        ba = fam.get("burst_alpha", 0.0)
        se = v6.base_searcher(fam["scheme"], short=True, margin=0.0, rescore="glocal", wildcard=True, prune=0.3,
                              clip=(12.0, 4.0), burst_alpha=ba, use_banded=True)
        for _, sub in se.table:
            sub.rescore_clip_q = clip_fn
        key = f"{fam['scheme']}|True|0.0|glocal|True|cclip={beta:g},{thr:g}|ba={ba:g}"
        Sbar, Svar, coefs = v6.fit_null(se, fam["scheme"], key, clean=True, bins=v6.BINS_FULL, drop_logm=True)
        return NullAdjusted(se, Sbar, Svar, coefs, v6.BINS_FULL, interp=True).search
    return factory


if __name__ == "__main__":
    beta = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
    name = f"x10_cclip_b{beta:g}"
    fn = mk_compclip(beta=beta, thr=2.4)
    res = tc.evaluate(name, fn, owner="exp")

    # Compare against v9 dev/val (x6_clip_12_4 for orig/real/chim; x7_burst_a0.67_c12_4 for sim3)
    for fname, fam in tc.families().items():
        ref = "x7_burst_a0.67_c12_4" if fname == "sim3" else "x6_clip_12_4"
        for s in fam["sets"]:
            b = tc.load_result(ref, s, owner="exp")
            tc.compare(res[s], b, f"{name} vs v9 [{fname} {s}]")
    tc.realised_fpr(name, fn, fams=("orig", "real", "sim3"), owner="exp")
