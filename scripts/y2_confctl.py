"""Confidence controls for frozen v9: rebuild everything (PSSMs, index, burst split, KA stats, null model) from a modified
confidence track by swapping the genome loader, then dump per-query scores (y1_scores format).
usage: y2_confctl.py VARIANT [family ...]   VARIANT in true, mean, perm0, perm1, perm2"""
import hashlib, os, sys, time
import numpy as np
import common
from y1_scores import summarise, NULLS

VARIANT = sys.argv[1]
FAMS = sys.argv[2:] or ["orig", "real", "sim3", "chim"]
VD = common.RES / "team" / "eval2" / "confctl" / VARIANT
SEEDS = {"perm0": 5610, "perm1": 5611, "perm2": 5612}


def modified(conf):
    if VARIANT == "true":
        return conf.copy()
    if VARIANT == "mean":
        return np.full_like(conf, conf.mean())
    return np.random.default_rng(SEEDS[VARIANT]).permutation(conf)


def patch():
    seq, conf = common.load()
    cm = modified(conf)
    res = VD / "results"
    (res / "loop").mkdir(parents=True, exist_ok=True)
    if not (VD / "devsets").exists():
        os.symlink(common.ROOT / "devsets", VD / "devsets")  # fit_null reads RES.parent/devsets/reserved4.npy
    new_load = lambda: (seq, cm)
    common.load = new_load
    common.RES = res
    common.get_pssm.cache_clear()
    import v6, team_common, final_method
    v6.load, v6.RES = new_load, res
    team_common.load = new_load
    final_method.load = new_load
    return seq, conf, cm


def main():
    seq, conf, cm = patch()
    import team_common as tc
    np.save(VD / "conf_summary.npy", np.array([cm.mean(), cm.std(), np.corrcoef(conf, cm)[0, 1] if cm.std() > 0 else 0.0]))
    out = VD / "scores"
    out.mkdir(exist_ok=True)
    F = tc.families()
    runners = {}
    for fn in FAMS:
        fam = F[fn]
        key = f"{fam['scheme']}|ba={fam['burst_alpha']}"
        if key not in runners:
            t = time.perf_counter()
            runners[key] = tc._runner(tc.v9, fam, False)
            h = hashlib.md5(np.ascontiguousarray(common.get_pssm(fam["scheme"], 0.1)).tobytes()).hexdigest()[:8]
            print(f"{VARIANT}: built v9 for {key} in {time.perf_counter() - t:.0f}s, pssm md5 {h}", flush=True)
        run = runners[key]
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
            np.savez_compressed(f, **summarise(hits, qs, pos), ms=ms, model_key=key, variant=VARIANT)
            print(f"{VARIANT} {fn} {s} n={len(hits)} {ms:.1f} ms/q", flush=True)


if __name__ == "__main__":
    main()
