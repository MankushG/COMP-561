"""EXT-4: Localized low-complexity null features (null_features_lc) trained on clean 50/50 shuffled+reversed
segments (from allowed_intervals, never touching nullval/nullrev), on top of x2_clip14."""
import os
os.environ.setdefault("TEAM_NPROC", "4")
import v6
import team_common as tc
from probalign.combine import null_features_lc

def v8_lc(fam):
    return v6.build(fam["scheme"], margin=0.0, prune=0.3, clean=True,
                    bins=v6.BINS_FULL, interp=True, drop_logm=True,
                    feats=null_features_lc, clip=14.0, mix_rev=True).search

base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}
x2 = {s: tc.load_result("x2_clip14", s, owner="exp") for fam in tc.families().values() for s in fam["sets"]}

res = tc.evaluate("x5_c14_lc_mixrev", v8_lc, owner="exp")
for fam in tc.families().values():
    for s in fam["sets"]:
        tc.compare(res[s], base[s], f"x5_c14_lc_mixrev vs v7 [{fam['name']} {s}]")
        tc.compare(res[s], x2[s], f"x5_c14_lc_mixrev vs x2_clip14 [{fam['name']} {s}]")
tc.realised_fpr("x5_c14_lc_mixrev", v8_lc, fams=("orig", "real", "sim3"), owner="exp")
