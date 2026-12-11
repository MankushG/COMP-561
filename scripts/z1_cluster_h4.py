"""Z1: chunk-clustered robustness of the heldout4 comparisons (read-only; no method is run).
usage: python3 z1_cluster_h4.py [B]"""
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
F4 = ROOT / "results" / "final4"
H4 = ROOT / "heldout4"
OUT = ROOT / "results" / "team" / "eval2" / "z1_cluster_h4.json"
B = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
L = 604466
DEV_END = int(0.8 * L)
FAMS = ("orig", "real", "sim3", "chim")
FINAL = "v9 (Bayesian clip + Markov burst + banded)"
REFS = ("v7", "v3 (JC, glocal + margin)", "control (ML sequence, k=7, local)", "NCBI blastn word 7")
ABL = ("FINAL - Bayesian soft-clipping (pure glocal)", "FINAL - Markov burst-error DP (indep. cols)",
       "FINAL - glocal re-rank (local scores)", "FINAL - composition-aware null", "FINAL - uncertainty model (ML scores)",
       "FINAL - evolutionary model (Jukes-Cantor)", "FINAL - short-query candidates", "FINAL - adaptive wildcard")


def tag(name):
    return name.replace(" ", "_").replace("/", "-")


def load_sens(name, fam):
    f = F4 / f"{tag(name)}__{fam}.npz"
    if not f.exists():
        return None, None
    z = np.load(f)
    return z["sens"].astype(float), z["length"]


def chunk_ids(fam, resv):
    with np.load(H4 / f"{fam}.npz", allow_pickle=False) as z:
        start, length = z["start"], z["length"]
    cid = np.full(len(start), -1)
    for k, (a, b) in enumerate(resv):
        cid[(start >= a) & (start < b)] = k
    return cid, length


def boot_idx(nc, rng):
    return rng.integers(0, nc, size=(B, nc))


def cluster_means(x, cid, nc):
    s = np.bincount(cid, weights=x, minlength=nc)
    n = np.bincount(cid, minlength=nc).astype(float)
    return s, n


def boot_mean(x, cid, nc, idx):
    s, n = cluster_means(x, cid, nc)
    return s[idx].sum(1) / n[idx].sum(1)


def ci(v, lo=2.5, hi=97.5):
    return [float(np.percentile(v, lo)), float(np.percentile(v, hi))]


def main():
    resv = np.load(ROOT / "devsets" / "reserved4.npy")
    nc = len(resv)
    outside = [k for k, (a, _) in enumerate(resv) if a >= DEV_END]
    rng = np.random.default_rng(561)
    idx = boot_idx(nc, rng)
    res = {"meta": dict(B=B, seed=561, clusters=int(nc), cluster="reserved4 3-kb chunk", dev_end=DEV_END,
                        outside_dev_chunks=[[int(a), int(b)] for a, b in resv[outside]],
                        note="percentile CIs from resampling chunks with replacement (paired across methods); "
                             "simultaneous ablation intervals by bootstrap max-|t|")}
    abl_est, abl_boot, abl_keys = [], [], []
    for fam in FAMS:
        cid, hl = chunk_ids(fam, resv)
        v9, l9 = load_sens(FINAL, fam)
        assert len(v9) == len(cid) and np.array_equal(l9, hl), fam
        assert (cid >= 0).all(), fam
        n_per = np.bincount(cid, minlength=nc)
        fr = {"n": int(len(v9)), "queries_per_chunk": [int(n_per.min()), int(n_per.max())],
              "chunks_with_queries": int((n_per > 0).sum())}
        fr["v9"] = {"sens": float(v9.mean()), "ci_cluster": ci(boot_mean(v9, cid, nc, idx))}
        comps = {}
        for name in REFS + ABL:
            x, lx = load_sens(name, fam)
            if x is None:
                continue
            assert np.array_equal(lx, hl), (name, fam)
            d = v9 - x
            db = boot_mean(d, cid, nc, idx)
            s, n = cluster_means(d, cid, nc)
            per = np.where(n > 0, s / np.maximum(n, 1), np.nan)
            loro = [(s.sum() - s[k]) / (n.sum() - n[k]) for k in range(nc) if n[k] > 0]
            so, no = s[outside].sum(), n[outside].sum()
            xs, xn = cluster_means(x, cid, nc)
            vs, _ = cluster_means(v9, cid, nc)
            comps[name] = {
                "sens": float(x.mean()), "ci_cluster": ci(boot_mean(x, cid, nc, idx)),
                "v9_minus_pts": float(100 * d.mean()), "v9_minus_ci_cluster_pts": [100 * c for c in ci(db)],
                "boot_sd_pts": float(100 * db.std(ddof=1)),
                "chunks_v9_better": int((per > 0).sum()), "chunks_tied": int((per == 0).sum()),
                "chunks_v9_worse": int((per < 0).sum()),
                "loro_range_pts": [float(100 * min(loro)), float(100 * max(loro))],
                "outside_dev": {"n": int(no), "v9_sens": float(vs[outside].sum() / no), "other_sens": float(xs[outside].sum() / no),
                                "v9_minus_pts": float(100 * so / no),
                                "per_chunk_pts": [float(100 * s[k] / n[k]) for k in outside]},
            }
            if name in ABL:
                abl_est.append(d.mean())
                abl_boot.append(db)
                abl_keys.append(f"{name} | {fam}")
        fr["comparisons"] = comps
        res[fam] = fr
    est = np.array(abl_est)
    bt = np.array(abl_boot).T
    sd = bt.std(0, ddof=1)
    tmax = np.max(np.abs(bt - est) / np.where(sd > 0, sd, np.inf), axis=1)
    c = float(np.percentile(tmax, 95))
    res["ablation_simultaneous"] = {"family_size": len(abl_keys), "critical_value": c,
                                    "intervals_pts": {k: [float(100 * (e - c * s)), float(100 * (e + c * s))]
                                                      for k, e, s in zip(abl_keys, est, sd)}}
    OUT.write_text(json.dumps(res, indent=1))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
