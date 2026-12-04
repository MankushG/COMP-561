"""EXT-1: Fix collinear log(m) in NullAdjusted + log-length interpolation across 8 length bins."""
import os
os.environ.setdefault("TEAM_NPROC", "4")
import v6
import team_common as tc

def v7_nullfix(fam):
    return v6.build(fam["scheme"], margin=0.0, prune=0.3, clean=True,
                    bins=v6.BINS_FULL, interp=True, drop_logm=True).search

base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}
res = tc.evaluate("x1_nullfix", v7_nullfix, owner="exp")
for fam in tc.families().values():
    for s in fam["sets"]:
        tc.compare(res[s], base[s], f"x1_nullfix vs v7 [{fam['name']} {s}]")
tc.realised_fpr("x1_nullfix", v7_nullfix, fams=("orig", "real", "sim3"), owner="exp")
