"""EXT-5: Bayesian length-scaled soft-clipping C(m) = C0 + slope * log2(m / 50).
Sweeps (C0, slope) on clean orig + chim dev sets and checks realised FPR on nullval/nullrev (orig),
then --val validates the best setting across all 4 dev+val families."""
import os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import v6
import team_common as tc

base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}
x2 = {s: tc.load_result("x2_clip14", s, owner="exp") for fam in tc.families().values() for s in fam["sets"]}

def mk(c0, slope, null_n=2500):
    def factory(fam):
        se = v6.base_searcher(fam["scheme"], short=True, margin=0.0, rescore="glocal", wildcard=True, prune=0.3,
                              clip=(c0, slope))
        key = f"{fam['scheme']}|True|0.0|glocal|True|clip={c0:g}+{slope:g}lg" + ("" if null_n == 2500 else f"|n={null_n}")
        Sbar, Svar, coefs = v6.fit_null(se, fam["scheme"], key, n=null_n, clean=True, bins=v6.BINS_FULL, drop_logm=True)
        from probalign.combine import NullAdjusted
        return NullAdjusted(se, Sbar, Svar, coefs, v6.BINS_FULL, interp=True).search
    return factory

if len(sys.argv) > 1 and sys.argv[1] == "--val":
    c0, slope = float(sys.argv[2]), float(sys.argv[3])
    name = f"x6_clip_{c0:g}_{slope:g}"
    res = tc.evaluate(name, mk(c0, slope, 2500), owner="exp")
    for fam in tc.families().values():
        for s in fam["sets"]:
            tc.compare(res[s], base[s], f"{name} vs v7 [{fam['name']} {s}]")
            tc.compare(res[s], x2[s], f"{name} vs x2_clip14 [{fam['name']} {s}]")
    tc.realised_fpr(name, mk(c0, slope, 2500), fams=("orig", "real", "sim3"), owner="exp")
else:
    # Note: at m=30,50,70,100,140,200:
    # (12, 3): 9.8, 12.0, 13.5, 15.0, 16.5, 18.0
    # (13, 3): 10.8, 13.0, 14.5, 16.0, 17.5, 19.0
    # (12, 4): 9.1, 12.0, 13.9, 16.0, 17.9, 20.0
    # (13.5, 4): 10.6, 13.5, 15.4, 17.5, 19.4, 21.5
    for c0, slope in ((12.0, 3.0), (13.0, 3.0), (12.0, 4.0), (13.5, 4.0)):
        name = f"x6_sw_{c0:g}_{slope:g}"
        fn = mk(c0, slope, 1200)
        res = tc.evaluate(name, fn, fams=("orig", "chim"), which=(0,), owner="exp")
        for fname in ("orig", "chim"):
            s = tc.families()[fname]["sets"][0]
            tc.compare(res[s], x2[s], f"{name} vs x2_clip14 [{fname} {s}]")
