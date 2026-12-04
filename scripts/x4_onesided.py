"""EXT-4: Compare one-sided soft-clipping (clip=14, one_sided=True) and localized complexity null features
(null_features_lc) to reduce reversed-null FPR while keeping full chim/orig/real/sim3 sensitivity."""
import os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import v6
import team_common as tc
from probalign.combine import null_features, null_features_lc

def mk(clip=14.0, one_sided=True, lc=False, go2=None, ge2=None, pad=8):
    feats = null_features_lc if lc else null_features
    return lambda fam: v6.build(fam["scheme"], margin=0.0, prune=0.3, clean=True,
                                bins=v6.BINS_FULL, interp=True, drop_logm=True,
                                feats=feats, clip=clip, one_sided=one_sided,
                                go2=go2, ge2=ge2, rescore_pad=pad).search

mode = sys.argv[1] if len(sys.argv) > 1 else "1s"
go2 = float(sys.argv[2]) if len(sys.argv) > 2 else None
ge2 = float(sys.argv[3]) if len(sys.argv) > 3 else None
pad = 24 if go2 is not None else 8
lc = (mode == "1s_lc")
name = f"x4_{mode}" + ("" if go2 is None else f"_g2_{go2:g}_{ge2:g}")
fn = mk(14.0, one_sided=True, lc=lc, go2=go2, ge2=ge2, pad=pad)

base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}
x2 = {s: tc.load_result("x2_clip14", s, owner="exp") for fam in tc.families().values() for s in fam["sets"]}

res = tc.evaluate(name, fn, owner="exp")
for fam in tc.families().values():
    for s in fam["sets"]:
        tc.compare(res[s], base[s], f"{name} vs v7 [{fam['name']} {s}]")
        tc.compare(res[s], x2[s], f"{name} vs x2_clip14 [{fam['name']} {s}]")
tc.realised_fpr(name, fn, fams=("orig", "real", "sim3"), owner="exp")
