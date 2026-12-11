"""Z6: scoring-only confidence control. The seed index (adaptive wildcards) and candidate generation are built from the
true confidences; only the scoring PSSM (and everything fitted from it: KA statistics, composition null) uses a constant
confidence equal to the genome mean. Substitution model (JC / K2P+CpG), gaps and clipping unchanged; burst model off.
The paired 'true' arm is v9 with burst_alpha=0 (v9 dumps for orig/real/chim, a_noburst for sim3).
usage: z6_scoreconf.py [family ...]"""
import hashlib, os, sys, time
from functools import lru_cache
import numpy as np
import common
from y1_scores import summarise, NULLS

FAMS = sys.argv[1:] or ["orig", "real", "sim3", "chim"]
VD = common.RES / "team" / "eval2" / "z6" / "scoremean"


def patch():
    seq, conf = common.load()
    cm = np.full_like(conf, conf.mean())
    res = VD / "results"
    (res / "loop").mkdir(parents=True, exist_ok=True)
    if not (VD / "devsets").exists():
        os.symlink(common.ROOT / "devsets", VD / "devsets")
    base = common.get_pssm.__wrapped__
    true_load = common.load

    @lru_cache(maxsize=None)
    def gp(scheme, mu_s):
        common.load = lambda: (seq, cm)
        try:
            return base(scheme, mu_s)
        finally:
            common.load = true_load

    common.get_pssm = gp
    common.RES = res
    import v6
    v6.get_pssm, v6.RES = gp, res
    return conf, cm


def main():
    conf, cm = patch()
    import team_common as tc
    out = VD / "scores"
    out.mkdir(exist_ok=True)
    F = tc.families()
    for fn in FAMS:
        fam = dict(F[fn], burst_alpha=0.0)
        key = f"{fam['scheme']}|ba=0.0"
        t = time.perf_counter()
        run = tc._runner(tc.v9, fam, False)
        print(f"scoremean: built v9 (burst off) for {fn} in {time.perf_counter() - t:.0f}s, mean conf {cm[0]:.4f}", flush=True)
        mk = hashlib.md5(key.encode()).hexdigest()[:6]
        jobs = [(s, True, out / f"v9__{s}.npz") for s in fam["sets"]]
        jobs += [(s, False, out / f"v9__{s}__{mk}.npz") for s in NULLS]
        for s, pos, f in jobs:
            if f.exists():
                continue
            qs = tc.qset(s)
            t = time.perf_counter()
            hits = run(qs["queries"])
            ms = (time.perf_counter() - t) / len(hits) * 1e3
            np.savez_compressed(f, **summarise(hits, qs, pos), ms=ms, model_key=key)
            print(f"scoremean {fn} {s} n={len(hits)} {ms:.1f} ms/q", flush=True)


if __name__ == "__main__":
    main()
