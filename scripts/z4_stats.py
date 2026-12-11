"""Z4: multiplicity control for the matched-FPR comparisons, sensitivity of the v9 - v7 reversed-null deficit,
and equivalence bounds for v9 vs v7 on heldout4. Reads saved score dumps and results/final4 only; runs no method.
usage: z4_stats.py part [B]   part in {mult, deficit, equiv}"""
import json, sys
import numpy as np
from common import RES
import team_common as tc
from probalign.combine import min_window_dent
from y1_fpr_curves import ALPHAS, BLOCK, load, load_null, curve, at_fpr, resample

OUT = RES / "team" / "eval2" / "z4"
NULLS = ("nullc", "nullval", "nullrev")
MKEY = {"nullval": "shuffled", "nullrev": "reversed"}


def data(meths, fam, s):
    D = {m: {"pos": load(m, fam, s), **{ns: load_null(m, fam, ns) for ns in NULLS}} for m in meths}
    ref = D[meths[0]]
    for m in meths[1:]:
        for k in ("pos",) + NULLS:
            assert np.array_equal(D[m][k]["length"], ref[k]["length"]), (m, s, k)
    blocks = {k: ref[k]["start"] // BLOCK for k in ("pos",) + NULLS}
    return D, blocks


def matched(d, ix, t=0.01):
    c = curve(d, ALPHAS, ix)
    return {ns: float(at_fpr(c[ns], c["sens"], (t,))[0]) for ns in MKEY}


def boot_p(v):
    v = v[np.isfinite(v)]
    n = len(v)
    return float(min(1.0, 2 * min((np.sum(v <= 0) + 1) / (n + 1), (np.sum(v >= 0) + 1) / (n + 1))))


def holm(p):
    p = np.asarray(p)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj


def part_mult(B):
    meths = ["v9", "blast", "v7", "control", "bt2_s1", "bt2_vsl_l10"]
    F = tc.families()
    out = {"meta": dict(B=B, seed=561, target_fpr=0.01, block_bp=BLOCK,
                        note="positives resampled in 3-kb origin blocks, nulls iid, thresholds recalibrated per replicate "
                             "(as Y1). Family = 40 comparisons per split (5 references x 4 families x 2 nulls). "
                             "p_boot = two-sided percentile bootstrap p; p_z from est/sd; Holm within split; "
                             "simultaneous 95% intervals by bootstrap max-|t| over the 40 comparisons."), "splits": {}}
    for w, split in enumerate(("dev", "val")):
        rows, reps = [], []
        for fn, fam in F.items():
            s = fam["sets"][w]
            D, blocks = data(meths, fam, s)
            full = {k: np.arange(len(v)) for k, v in blocks.items()}
            pt = {m: matched(D[m], full) for m in meths}
            rng = np.random.default_rng(561)
            bs = {m: {ns: np.empty(B) for ns in MKEY} for m in meths}
            for b in range(B):
                ix = resample(blocks, rng, "block")
                for m in meths:
                    r = matched(D[m], ix)
                    for ns in MKEY:
                        bs[m][ns][b] = r[ns]
            for m in meths[1:]:
                for ns in MKEY:
                    d = 100 * (bs["v9"][ns] - bs[m][ns])
                    rows.append(dict(family=fn, set=s, other=m, null=MKEY[ns],
                                     v9=pt["v9"][ns], other_sens=pt[m][ns], est_pts=100 * (pt["v9"][ns] - pt[m][ns]),
                                     n_finite=int(np.isfinite(d).sum())))
                    reps.append(d)
            print(split, fn, "done", flush=True)
        R = np.array(reps)
        est = np.array([r["est_pts"] for r in rows])
        sd = np.nanstd(R, axis=1, ddof=1)
        ok = np.isfinite(est) & (sd > 0)
        T = np.abs((R[ok] - est[ok, None]) / sd[ok, None])
        crit = float(np.nanpercentile(np.nanmax(T, axis=0), 95))
        pb = np.array([boot_p(R[i]) if ok[i] else np.nan for i in range(len(rows))])
        from scipy.stats import norm
        pz = np.where(ok, 2 * norm.sf(np.abs(est / np.where(sd > 0, sd, np.nan))), np.nan)
        hb, hz = np.full(len(rows), np.nan), np.full(len(rows), np.nan)
        hb[ok], hz[ok] = holm(pb[ok]), holm(pz[ok])
        for i, r in enumerate(rows):
            r.update(sd_pts=float(sd[i]), ci_marginal=np.nanpercentile(R[i], [2.5, 97.5]).tolist() if ok[i] else None,
                     ci_simultaneous=[float(est[i] - crit * sd[i]), float(est[i] + crit * sd[i])] if ok[i] else None,
                     p_boot=float(pb[i]), p_z=float(pz[i]), holm_boot=float(hb[i]), holm_z=float(hz[i]))
        out["splits"][split] = dict(n_comparisons=int(ok.sum()), crit_maxT=crit, rows=rows)
    (OUT / "z4_mult.json").write_text(json.dumps(out, indent=1))


def lc_mask(name, n_expect, thr=2.4, minlen=100):
    """True for nulls the X10 rule calls low-complexity (length >= minlen and min 20-bp dinucleotide entropy < thr)."""
    q = tc.qset(name)
    assert len(q["length"]) == n_expect
    ent = np.array([min_window_dent(np.asarray(x)) for x in q["queries"]])
    return ent, np.asarray(q["length"])


def part_deficit(B):
    meths = ["v9", "v7"]
    F = tc.families()
    out = {"meta": dict(B=B, seed=561, block_bp=BLOCK, note="v9 - v7 sensitivity at matched realised FPR (pts)."), "sets": {}}
    ent = {}
    for fn, fam in F.items():
        Ds = {}
        for w, s in enumerate(fam["sets"]):
            D, blocks = data(meths, fam, s)
            Ds[s] = (D, blocks)
            if not ent:
                for ns in NULLS:
                    e, L = lc_mask(ns, len(blocks[ns]))
                    assert np.array_equal(L, D["v9"][ns]["length"]), ns
                    ent[ns] = e
            full = {k: np.arange(len(v)) for k, v in blocks.items()}
            r = {}
            pt = {m: matched(D[m], full) for m in meths}
            r["point"] = {MKEY[ns]: 100 * (pt["v9"][ns] - pt["v7"][ns]) for ns in MKEY}
            # variance decomposition: resample only positives, only nulls, both
            for mode in ("pos_only", "null_only", "both"):
                rng = np.random.default_rng(561)
                v = {ns: np.empty(B) for ns in MKEY}
                for b in range(B):
                    ix = resample(blocks, rng, "block")
                    if mode == "pos_only":
                        ix = {k: (ix[k] if k == "pos" else full[k]) for k in ix}
                    elif mode == "null_only":
                        ix = {k: (full[k] if k == "pos" else ix[k]) for k in ix}
                    a, c = matched(D["v9"], ix), matched(D["v7"], ix)
                    for ns in MKEY:
                        v[ns][b] = 100 * (a[ns] - c[ns])
                r[mode] = {MKEY[ns]: dict(sd=float(np.nanstd(v[ns], ddof=1)), ci=np.nanpercentile(v[ns], [2.5, 97.5]).tolist(),
                                          p_boot=boot_p(v[ns])) for ns in MKEY}
            # by query length (positives and nulls restricted to that length)
            r["by_length"] = {}
            for m_len in np.unique(D["v9"]["pos"]["length"]):
                sub = {k: np.nonzero(D["v9"][k]["length"] == m_len)[0] for k in ("pos",) + NULLS}
                Dl = {m: {k: {f: x[sub[k]] for f, x in D[m][k].items()} for k in sub} for m in meths}
                bl = {k: blocks[k][sub[k]] for k in sub}
                loc = {k: np.arange(len(v)) for k, v in bl.items()}
                a, c = matched(Dl["v9"], loc), matched(Dl["v7"], loc)
                rng = np.random.default_rng(561)
                v = {ns: np.empty(B) for ns in MKEY}
                for b in range(B):
                    ix = resample(bl, rng, "block")
                    x, y = matched(Dl["v9"], ix), matched(Dl["v7"], ix)
                    for ns in MKEY:
                        v[ns][b] = 100 * (x[ns] - y[ns])
                r["by_length"][int(m_len)] = {MKEY[ns]: dict(est=100 * (a[ns] - c[ns]), v9=a[ns], v7=c[ns],
                                                             ci=np.nanpercentile(v[ns], [2.5, 97.5]).tolist(), p_boot=boot_p(v[ns]))
                                              for ns in MKEY}
            # drop low-complexity nulls (X10 rule) from calibration and test nulls
            keep = {k: (np.arange(len(blocks[k])) if k == "pos" else
                        np.nonzero(~((ent[k] < 2.4) & (D["v9"][k]["length"] >= 100)))[0]) for k in blocks}
            a, c = matched(D["v9"], keep), matched(D["v7"], keep)
            rng = np.random.default_rng(561)
            v = {ns: np.empty(B) for ns in MKEY}
            bl = {k: blocks[k][keep[k]] for k in keep}
            for b in range(B):
                ix0 = resample(bl, rng, "block")
                ix = {k: keep[k][ix0[k]] for k in keep}
                x, y = matched(D["v9"], ix), matched(D["v7"], ix)
                for ns in MKEY:
                    v[ns][b] = 100 * (x[ns] - y[ns])
            r["drop_lowcomplexity_nulls"] = {"n_dropped": {k: int(len(blocks[k]) - len(keep[k])) for k in NULLS},
                                             **{MKEY[ns]: dict(est=100 * (a[ns] - c[ns]), ci=np.nanpercentile(v[ns], [2.5, 97.5]).tolist(),
                                                               p_boot=boot_p(v[ns])) for ns in MKEY}}
            # reversed-null false positives at nominal 1% (nullc) by length and complexity
            fp = {}
            for m in meths:
                c0 = curve(D[m], np.array([0.01]), {k: np.arange(len(v)) for k, v in blocks.items()})
                Ls, th = __import__("y1_fpr_curves").thresholds(D[m]["nullc"], np.arange(len(blocks["nullc"])), np.array([0.01]))
                T = __import__("y1_fpr_curves").per_query_thr(Ls, th, D[m]["nullrev"]["length"])[0]
                hit = D[m]["nullrev"]["top"] > T
                lo = (ent["nullrev"] < 2.4)
                fp[m] = dict(rate=float(c0["nullrev"][0]), n=int(hit.sum()), n_lowcomplexity=int((hit & lo).sum()),
                             by_length={int(L): int(hit[D[m]["nullrev"]["length"] == L].sum()) for L in np.unique(D[m]["nullrev"]["length"])})
            r["nullrev_fp_at_nominal_1pct"] = fp
            out["sets"][f"{fn}|{s}"] = r
            print(fn, s, r["point"], flush=True)
        # pooled dev + validation positives (same nulls)
        (Da, ba), (Db, bb) = Ds[fam["sets"][0]], Ds[fam["sets"][1]]
        P = {m: {"pos": {k: np.concatenate([Da[m]["pos"][k], Db[m]["pos"][k]]) for k in ("top", "cred", "length", "start")},
                 **{ns: Da[m][ns] for ns in NULLS}} for m in meths}
        pb = {"pos": np.concatenate([ba["pos"], bb["pos"] + 10 ** 6]), **{ns: ba[ns] for ns in NULLS}}
        full = {k: np.arange(len(v)) for k, v in pb.items()}
        a, c = matched(P["v9"], full), matched(P["v7"], full)
        rng = np.random.default_rng(561)
        v = {ns: np.empty(B) for ns in MKEY}
        for b in range(B):
            ix = resample(pb, rng, "block")
            x, y = matched(P["v9"], ix), matched(P["v7"], ix)
            for ns in MKEY:
                v[ns][b] = 100 * (x[ns] - y[ns])
        out["sets"][f"{fn}|pooled"] = {MKEY[ns]: dict(est=100 * (a[ns] - c[ns]), ci=np.nanpercentile(v[ns], [2.5, 97.5]).tolist(),
                                                      p_boot=boot_p(v[ns])) for ns in MKEY}
        print(fn, "pooled", out["sets"][f"{fn}|pooled"], flush=True)
    y1 = json.loads((RES / "team" / "eval2" / "y1_fpr_curves.json").read_text())["results"]
    out["fpr_grid_from_y1"] = {k: {MKEY[ns]: {t: dict(est=100 * x["v9_minus_this"], ci_block=[100 * u for u in x["v9_minus_this_ci_block"]])
                                              for t, x in v["methods"]["v7"]["matched_realised_fpr"][ns].items()}
                                   for ns in MKEY} for k, v in y1.items()}
    (OUT / "z4_deficit.json").write_text(json.dumps(out, indent=1, default=float))


def part_equiv(B):
    """TOST-style 90% intervals for v9 - v7 on heldout4 at nominal 1% (paired iid bootstrap and exact McNemar-based),
    plus the chunk-clustered interval from Z1's bootstrap sd. Reads results/final4 and z1 json only."""
    F4 = RES / "final4"
    z1 = json.loads((RES / "team" / "eval2" / "z1_cluster_h4.json").read_text())
    tag = lambda n: n.replace(" ", "_").replace("/", "-")
    out = {"meta": dict(B=B, seed=561, note="equivalence margin = smallest delta with the 90% CI inside [-delta, +delta] (TOST at 5%). "
                                             "Nominal-1% thresholds: v9's reversed-null FPR is higher than v7's, so this is not matched specificity.")}
    for fam in ("orig", "real", "sim3", "chim"):
        a = np.load(F4 / f"{tag('v9 (Bayesian clip + Markov burst + banded)')}__{fam}.npz")["sens"].astype(float)
        b = np.load(F4 / f"v7__{fam}.npz")["sens"].astype(float)
        d = a - b
        rng = np.random.default_rng(561)
        bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(B)]) * 100
        est = 100 * d.mean()
        ci90 = np.percentile(bs, [5, 95]).tolist()
        sd_c = z1[fam]["comparisons"]["v7"]["boot_sd_pts"]
        ci90c = [est - 1.645 * sd_c, est + 1.645 * sd_c]
        out[fam] = dict(n=int(len(d)), est_pts=est, n_v9_higher=int((d > 0).sum()), n_v7_higher=int((d < 0).sum()),
                        ci90_iid=ci90, margin_iid=float(max(abs(ci90[0]), abs(ci90[1]))),
                        ci90_cluster_normal=ci90c, margin_cluster=float(max(abs(ci90c[0]), abs(ci90c[1]))))
        print(fam, out[fam], flush=True)
    (OUT / "z4_equiv.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    part = sys.argv[1]
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    {"mult": part_mult, "deficit": part_deficit, "equiv": part_equiv}[part](B)
