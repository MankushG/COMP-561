"""EXT-7: Candidate recovery for fragmented/repeat/burst queries (sim3 + orig/real/chim):
16/29 of sim3's seeded-but-lost indel queries were dropped by rescore_top (20/10), and 11 by t_ungapped (14/20).
Tests wider rescore_top / max_gapped and softer ungapped trigger on clean dev sets first, then --val on all 4 families."""
import os, sys
os.environ.setdefault("TEAM_NPROC", "4")
import v6, team_common as tc
from probalign.combine import NullAdjusted

def mk(clip, burst_alpha, short_cut, top_s, top_l, tu_s, tu_l, mg_s, mg_l, null_n=2500):
    def factory(fam):
        ba = burst_alpha.get(fam["name"], 0.0) if isinstance(burst_alpha, dict) else burst_alpha
        se = v6.base_searcher(fam["scheme"], short=True, margin=0.0, rescore="glocal", wildcard=True, prune=0.3,
                              clip=clip, burst_alpha=ba, short_cut=short_cut, top_short=top_s, top_long=top_l,
                              tu_short=tu_s, tu_long=tu_l, mg_short=mg_s, mg_long=mg_l)
        ctag = f"{clip[0]:g}+{clip[1]:g}lg" if isinstance(clip, tuple) else f"{clip:g}"
        key = f"{fam['scheme']}|True|0.0|glocal|True|clip={ctag}|ba={ba:g}|cand={short_cut},{top_s},{top_l},{tu_s:g},{tu_l:g},{mg_s},{mg_l}"
        if null_n != 2500:
            key += f"|n={null_n}"
        Sbar, Svar, coefs = v6.fit_null(se, fam["scheme"], key, n=null_n, clean=True, bins=v6.BINS_FULL, drop_logm=True)
        return NullAdjusted(se, Sbar, Svar, coefs, v6.BINS_FULL, interp=True).search
    return factory

if __name__ == "__main__":
    prev_name = sys.argv[1]
    clip = (float(sys.argv[2]), float(sys.argv[3]))
    prev = {s: tc.load_result(prev_name, s, owner="exp") for fam in tc.families().values() for s in fam["sets"] if s in ("dev", "dev3", "devval", "devval3") or "--val" in sys.argv}
    if "--val" in sys.argv:
        i = sys.argv.index("--val") + 1
        sc, ts, tl, tus, tul, mgs, mgl = int(sys.argv[i]), int(sys.argv[i+1]), int(sys.argv[i+2]), float(sys.argv[i+3]), float(sys.argv[i+4]), int(sys.argv[i+5]), int(sys.argv[i+6])
        name = f"x8_cand_{sc}_{ts}_{tl}_{tus:g}_{tul:g}"
        fn = mk(clip, {"sim3": 0.67}, sc, ts, tl, tus, tul, mgs, mgl, 2500)
        res = tc.evaluate(name, fn, owner="exp")
        base = {s: tc.load_result("v7", s) for fam in tc.families().values() for s in fam["sets"]}
        for fam in tc.families().values():
            for s in fam["sets"]:
                tc.compare(res[s], prev[s], f"{name} vs {prev_name} [{fam['name']} {s}]")
                tc.compare(res[s], base[s], f"{name} vs v7 [{fam['name']} {s}]")
        tc.realised_fpr(name, fn, fams=("orig", "real", "sim3"), owner="exp")
    else:
        for sc, ts, tl, tus, tul, mgs, mgl in (
            (70, 50, 30, 14.0, 16.0, 80, 50),
            (105, 50, 30, 12.0, 16.0, 90, 50),
        ):
            name = f"x8_sw_{sc}_{ts}_{tl}_{tus:g}_{tul:g}"
            res = tc.evaluate(name, mk(clip, {"sim3": 0.67}, sc, ts, tl, tus, tul, mgs, mgl, 1200), fams=("sim3", "orig"), which=(0,), owner="exp")
            for fname in ("sim3", "orig"):
                s = tc.families()[fname]["sets"][0]
                tc.compare(res[s], prev[s], f"{name} vs {prev_name} [{fname} {s}]")
