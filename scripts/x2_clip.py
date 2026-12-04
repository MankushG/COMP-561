"""EXT-2: Sweep single-pass soft-clipped glocal penalty C on clean dev sets (orig + chim share marginal),
then validate the chosen C on dev + val across all four families."""
import os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import v6
import team_common as tc

base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}
x1 = {s: tc.load_result("x1_nullfix", s, owner="exp") for fam in tc.families().values() for s in fam["sets"]}

def mk(clip, null_n=2500):
    def factory(fam):
        se = v6.base_searcher(fam["scheme"], short=True, margin=0.0, rescore="glocal", wildcard=True, prune=0.3, clip=clip)
        key = f"{fam['scheme']}|True|0.0|glocal|True|clip={clip:g}" + ("" if null_n == 2500 else f"|n={null_n}")
        Sbar, Svar, coefs = v6.fit_null(se, fam["scheme"], key, n=null_n, clean=True, bins=v6.BINS_FULL, drop_logm=True)
        from probalign.combine import NullAdjusted
        return NullAdjusted(se, Sbar, Svar, coefs, v6.BINS_FULL, interp=True).search
    return factory

if len(sys.argv) > 1 and sys.argv[1] == "--val":
    c = float(sys.argv[2])
    name = f"x2_clip{c:g}"
    res = tc.evaluate(name, mk(c, null_n=2500), owner="exp")
    for fam in tc.families().values():
        for s in fam["sets"]:
            tc.compare(res[s], base[s], f"{name} vs v7 [{fam['name']} {s}]")
            tc.compare(res[s], x1[s], f"{name} vs x1 [{fam['name']} {s}]")
    tc.realised_fpr(name, mk(c, null_n=2500), fams=("orig", "real", "sim3"), owner="exp")
else:
    for c in (8.0, 12.0, 16.0, 20.0):
        name = f"x2_sweep_clip{c:g}"
        res = tc.evaluate(name, mk(c, null_n=1200), fams=("orig", "chim"), which=(0,), owner="exp")
        for fname in ("orig", "chim"):
            s = tc.families()[fname]["sets"][0]
            tc.compare(res[s], x1[s], f"{name} vs x1 [{fname} {s}]")
