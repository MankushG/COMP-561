"""EXT-3: Test two-piece concave affine gaps + expanded glocal window padding on top of soft-clipped glocal
to recover long power-law indels in sim3 without hurting orig, real, or chim."""
import os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import v6
import team_common as tc
from probalign.combine import NullAdjusted

def mk(clip, go2, ge2, pad=24, null_n=2500):
    def factory(fam):
        se = v6.base_searcher(fam["scheme"], short=True, margin=0.0, rescore="glocal", wildcard=True, prune=0.3,
                              clip=clip, go2=go2, ge2=ge2, rescore_pad=pad)
        key = f"{fam['scheme']}|True|0.0|glocal|True|clip={clip:g}|g2={go2:g},{ge2:g}|pad={pad}"
        if null_n != 2500:
            key += f"|n={null_n}"
        Sbar, Svar, coefs = v6.fit_null(se, fam["scheme"], key, n=null_n, clean=True, bins=v6.BINS_FULL, drop_logm=True)
        return NullAdjusted(se, Sbar, Svar, coefs, v6.BINS_FULL, interp=True).search
    return factory

clip = float(sys.argv[1])
prev_name = f"x2_clip{clip:g}"
prev = {s: tc.load_result(prev_name, s, owner="exp") for fam in tc.families().values() for s in fam["sets"]}
base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}

if len(sys.argv) > 2 and sys.argv[2] == "--val":
    go2, ge2 = float(sys.argv[3]), float(sys.argv[4])
    name = f"x3_c{clip:g}_g2_{go2:g}_{ge2:g}"
    res = tc.evaluate(name, mk(clip, go2, ge2, pad=24, null_n=2500), owner="exp")
    for fam in tc.families().values():
        for s in fam["sets"]:
            tc.compare(res[s], base[s], f"{name} vs v7 [{fam['name']} {s}]")
            tc.compare(res[s], prev[s], f"{name} vs {prev_name} [{fam['name']} {s}]")
    tc.realised_fpr(name, mk(clip, go2, ge2, pad=24, null_n=2500), fams=("orig", "real", "sim3"), owner="exp")
else:
    for go2, ge2 in ((12.0, 0.3), (14.0, 0.25), (11.0, 0.4)):
        name = f"x3_sweep_c{clip:g}_g2_{go2:g}_{ge2:g}"
        res = tc.evaluate(name, mk(clip, go2, ge2, pad=24, null_n=1200), fams=("sim3", "orig"), which=(0,), owner="exp")
        for fname in ("sim3", "orig"):
            s = tc.families()[fname]["sets"][0]
            tc.compare(res[s], prev[s], f"{name} vs {prev_name} [{fname} {s}]")
