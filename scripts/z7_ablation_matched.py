"""Z7: leave-one-out ablations of frozen v9 at matched realised FPR (dev/validation score dumps from y1_scores.py a_*),
plus the scoring-only confidence control of Z6. usage: z7_ablation_matched.py [B]"""
import json, sys
import numpy as np
from scipy.stats import norm
from common import RES
import team_common as tc
from y1_fpr_curves import ALPHAS, BLOCK, curve, resample
import y1_fpr_curves as y1
from z4_stats import NULLS, MKEY, matched, boot_p, holm

SC = RES / "team" / "eval2" / "scores"
Z6 = RES / "team" / "eval2" / "z6" / "scoremean" / "scores"
OUT = RES / "team" / "eval2" / "z7_ablation_matched.json"
ABL = {"a_noclip": ("orig", "real", "sim3", "chim"), "a_noburst": ("sim3",), "a_jc": ("real", "sim3"),
       "a_nonull": ("orig", "real", "sim3", "chim"), "a_local": ("orig", "real", "sim3", "chim"),
       "a_ml": ("orig", "real", "sim3", "chim"), "z6_scoremean": ("orig", "real", "sim3", "chim")}


def load_any(method, fam, s, null):
    if method.startswith("z6"):
        import hashlib
        key = f"{fam['scheme']}|ba=0.0"
        f = Z6 / (f"v9__{s}__{hashlib.md5(key.encode()).hexdigest()[:6]}.npz" if null else f"v9__{s}.npz")
        z = np.load(f)
        return {k: z[k] for k in (("top", "length", "start") if null else ("top", "cred", "length", "start"))}
    return y1.load_null(method, fam, s) if null else y1.load(method, fam, s)


def ref_for(m, fn):
    """Paired reference arm: v9 itself, except the burst-off v9 (a_noburst) for the Z6 control on sim3."""
    return "a_noburst" if (m == "z6_scoremean" and fn == "sim3") else "v9"


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    F = tc.families()
    out = {"meta": dict(B=B, seed=561, target_fpr=0.01, block_bp=BLOCK,
                        note="ref - ablation sensitivity (pts) at matched realised 1% FPR; nullc-calibrated per-length thresholds "
                             "recalibrated per replicate; positives resampled in 3-kb blocks, nulls iid. "
                             "Simultaneous intervals: bootstrap max-|t| within split. Ref = v9 (a_noburst for z6 on sim3)."),
           "splits": {}}
    for w, split in enumerate(("dev", "val")):
        rows, reps = [], []
        for fn, fam in F.items():
            s = fam["sets"][w]
            ms = ["v9"] + sorted({m for m, fs in ABL.items() if fn in fs} | ({"a_noburst"} if fn == "sim3" else set()))
            D = {m: {"pos": load_any(m, fam, s, False), **{ns: load_any(m, fam, ns, True) for ns in NULLS}} for m in ms}
            for m in ms:
                for k in ("pos",) + NULLS:
                    assert np.array_equal(D[m][k]["length"], D["v9"][k]["length"]), (m, s, k)
            blocks = {k: D["v9"][k]["start"] // BLOCK for k in ("pos",) + NULLS}
            full = {k: np.arange(len(v)) for k, v in blocks.items()}
            pt = {m: matched(D[m], full) for m in ms}
            nom = {}
            for m in ms:
                a1 = int(np.nonzero(ALPHAS == 0.01)[0][0])
                c = curve(D[m], ALPHAS, full)
                nom[m] = {k: float(c[k][a1]) for k in ("sens", "nullval", "nullrev")}
            rng = np.random.default_rng(561)
            bs = {m: {ns: np.empty(B) for ns in MKEY} for m in ms}
            for b in range(B):
                ix = resample(blocks, rng, "block")
                for m in ms:
                    r = matched(D[m], ix)
                    for ns in MKEY:
                        bs[m][ns][b] = r[ns]
            for m in ms:
                if m not in ABL or fn not in ABL[m]:
                    continue
                ref = ref_for(m, fn)
                for ns in MKEY:
                    rows.append(dict(family=fn, set=s, ablation=m, ref=ref, null=MKEY[ns], ref_sens=pt[ref][ns], abl_sens=pt[m][ns],
                                     est_pts=100 * (pt[ref][ns] - pt[m][ns]), nominal_ref=nom[ref], nominal_abl=nom[m],
                                     nominal_diff_pts=100 * (nom[ref]["sens"] - nom[m]["sens"])))
                    reps.append(100 * (bs[ref][ns] - bs[m][ns]))
            print(split, fn, "done", flush=True)
        R = np.array(reps)
        est = np.array([r["est_pts"] for r in rows])
        sd = np.nanstd(R, axis=1, ddof=1)
        ok = np.isfinite(est) & (sd > 0)
        T = np.abs((R[ok] - est[ok, None]) / sd[ok, None])
        crit = float(np.nanpercentile(np.nanmax(T, axis=0), 95))
        pb = np.array([boot_p(R[i]) if ok[i] else np.nan for i in range(len(rows))])
        pz = np.where(ok, 2 * norm.sf(np.abs(est / np.where(sd > 0, sd, np.nan))), np.nan)
        hz = np.full(len(rows), np.nan)
        hz[ok] = holm(pz[ok])
        for i, r in enumerate(rows):
            r.update(sd_pts=float(sd[i]), ci_marginal=np.nanpercentile(R[i], [2.5, 97.5]).tolist(),
                     ci_simultaneous=[float(est[i] - crit * sd[i]), float(est[i] + crit * sd[i])],
                     p_boot=float(pb[i]), p_z=float(pz[i]), holm_z=float(hz[i]))
            print(split, r["family"], r["ablation"], r["null"], round(r["est_pts"], 2), [round(x, 2) for x in r["ci_marginal"]],
                  [round(x, 2) for x in r["ci_simultaneous"]], "nominal", round(r["nominal_diff_pts"], 2), flush=True)
        out["splits"][split] = dict(n_comparisons=int(ok.sum()), crit_maxT=crit, rows=rows)
    OUT.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
