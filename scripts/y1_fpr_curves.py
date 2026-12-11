"""Sensitivity vs realised FPR: thresholds calibrated per length on nullc at nominal alpha, FPR measured on nullval and nullrev.
Reads results/team/eval2/scores/ (y1_scores.py). Bootstrap: iid queries, or genomic blocks (origin // 3 kb) for positives with nulls iid (null sets have no origins); paired across methods.
usage: y1_fpr_curves.py [B] [methods...]"""
import csv, hashlib, json, sys
import numpy as np
from common import RES
import team_common as tc

SC = RES / "team" / "eval2" / "scores"
OUT = RES / "team" / "eval2"
ALPHAS = np.unique(np.r_[np.geomspace(3e-4, 0.2, 45), 0.01])
TARGETS = (0.001, 0.0025, 0.005, 0.01, 0.02, 0.05)
BLOCK = 3000
MKEY = {"v9": lambda f: f"{f['scheme']}|ba={f['burst_alpha']}", "v7": lambda f: f["scheme"],
        "control": lambda f: "fixed", "blast": lambda f: "blast",
        **{n: (lambda f, n=n: n) for n in ("bt2_vsl", "bt2_vsl_l10", "bt2_s1")},
        **{n: (lambda f: f"{f['scheme']}|ba={f['burst_alpha']}") for n in ("a_noclip", "a_noburst", "a_local", "a_nonull", "a_ml", "a_jc")}}


def load(method, fam, s):
    z = np.load(SC / f"{method}__{s}.npz")
    return {k: z[k] for k in ("top", "cred", "length", "start")}


def load_null(method, fam, s):
    mk = hashlib.md5(MKEY[method](fam).encode()).hexdigest()[:6]
    z = np.load(SC / f"{method}__{s}__{mk}.npz")
    return {k: z[k] for k in ("top", "length", "start")}


def thresholds(nc, idx, alphas):
    """(n_alpha, n_len) per-length (1-alpha) quantiles ('higher'), as metric.calibrate_thresholds."""
    top, L = nc["top"][idx], nc["length"][idx]
    Ls = np.unique(nc["length"])
    th = np.empty((len(alphas), len(Ls)))
    for j, m in enumerate(Ls):
        x = np.sort(top[L == m])
        pos = np.ceil((1 - alphas) * (len(x) - 1)).astype(int)
        th[:, j] = x[pos]
    return Ls.astype(float), th


def per_query_thr(Ls, th, lengths):
    """Thresholds for each query length: interp in log length (metric.threshold_for), clamped; -inf rows handled."""
    out = np.empty((th.shape[0], len(lengths)))
    lx = np.log(Ls)
    ql = np.log(lengths.astype(float))
    for a in range(th.shape[0]):
        t = th[a]
        if np.all(np.isfinite(t)):
            out[a] = np.interp(ql, lx, t)
        else:
            tt = np.where(np.isfinite(t), t, -1e9)
            out[a] = np.interp(ql, lx, tt)
    return out


def curve(d, alphas, ix):
    Ls, th = thresholds(d["nullc"], ix["nullc"], alphas)
    r = {}
    for ns in ("nullval", "nullrev"):
        n = d[ns]
        i = ix[ns]
        T = per_query_thr(Ls, th, n["length"][i])
        r[ns] = (n["top"][i][None, :] > T).mean(1)
    p, i = d["pos"], ix["pos"]
    T = per_query_thr(Ls, th, p["length"][i])
    r["sens"] = ((p["top"][i][None, :] > T) * p["cred"][i][None, :]).mean(1)
    return r


def at_fpr(fpr, sens, targets):
    f = np.maximum.accumulate(fpr)
    out = []
    for t in targets:
        if t < f[0] or t > f[-1]:
            out.append(np.nan)
            continue
        out.append(float(np.interp(t, f, sens)))
    return np.array(out)


def resample(n_blocks_of, rng, kind):
    """n_blocks_of: dict set -> block id array. Returns dict set -> index array."""
    ix = {}
    for s, b in n_blocks_of.items():
        if kind == "iid" or len(np.unique(b)) == 1:  # null sets store no origins: resample them iid
            ix[s] = rng.integers(0, len(b), len(b))
        else:
            u, inv = np.unique(b, return_inverse=True)
            members = [np.nonzero(inv == k)[0] for k in range(len(u))]
            pick = rng.integers(0, len(u), len(u))
            ix[s] = np.concatenate([members[k] for k in pick])
    return ix


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    meths = sys.argv[2:] or ["v9", "blast", "v7", "control"]
    F = tc.families()
    summary, rows = {}, []
    for fn, fam in F.items():
        for w, s in enumerate(fam["sets"]):
            D = {}
            for m in meths:
                try:
                    D[m] = {"pos": load(m, fam, s), **{ns: load_null(m, fam, ns) for ns in ("nullc", "nullval", "nullrev")}}
                except FileNotFoundError:
                    continue
            if not D:
                continue
            ref = next(iter(D.values()))
            blocks = {k: ref[k]["start"] // BLOCK for k in ("pos", "nullc", "nullval", "nullrev")}
            full = {k: np.arange(len(v)) for k, v in blocks.items()}
            point = {m: curve(d, ALPHAS, full) for m, d in D.items()}
            res = {"n_pos": len(full["pos"]), "n_blocks_pos": int(len(np.unique(blocks["pos"]))), "methods": {}}
            boot = {}
            for kind in ("iid", "block"):
                rng = np.random.default_rng(561)
                reps = {m: {"sens": [], "nullval": [], "nullrev": [], "m_val": [], "m_rev": []} for m in D}
                for _ in range(B):
                    ix = resample(blocks, rng, kind)
                    for m, d in D.items():
                        c = curve(d, ALPHAS, ix)
                        for k in ("sens", "nullval", "nullrev"):
                            reps[m][k].append(c[k])
                        reps[m]["m_val"].append(at_fpr(c["nullval"], c["sens"], TARGETS))
                        reps[m]["m_rev"].append(at_fpr(c["nullrev"], c["sens"], TARGETS))
                boot[kind] = {m: {k: np.array(v) for k, v in r.items()} for m, r in reps.items()}
            for m in D:
                pt = point[m]
                mm = {}
                for ns, mk in (("nullval", "m_val"), ("nullrev", "m_rev")):
                    est = at_fpr(pt[ns], pt["sens"], TARGETS)
                    mm[ns] = {f"{t:g}": {"sens": float(est[j]),
                                         **{f"ci_{kind}": np.nanpercentile(boot[kind][m][mk][:, j], [2.5, 97.5]).tolist() for kind in boot}}
                              for j, t in enumerate(TARGETS)}
                    if m != "v9" and "v9" in D:
                        dv = {kind: boot[kind]["v9"][mk] - boot[kind][m][mk] for kind in boot}
                        e9 = at_fpr(point["v9"][ns], point["v9"]["sens"], TARGETS)
                        for j, t in enumerate(TARGETS):
                            mm[ns][f"{t:g}"]["v9_minus_this"] = float(e9[j] - est[j])
                            for kind in boot:
                                mm[ns][f"{t:g}"][f"v9_minus_this_ci_{kind}"] = np.nanpercentile(dv[kind][:, j], [2.5, 97.5]).tolist()
                a1 = int(np.nonzero(ALPHAS == 0.01)[0][0])
                res["methods"][m] = {"matched_realised_fpr": mm,
                                     "nominal_1pct_alpha": float(ALPHAS[a1]),
                                     "at_nominal_1pct": {k: float(pt[k][a1]) for k in ("sens", "nullval", "nullrev")}}
                for a, al in enumerate(ALPHAS):
                    row = dict(family=fn, set=s, split="dev" if w == 0 else "val", method=m, alpha=al)
                    for k in ("sens", "nullval", "nullrev"):
                        row[k] = pt[k][a]
                        for kind in boot:
                            lo, hi = np.percentile(boot[kind][m][k][:, a], [2.5, 97.5])
                            row[f"{k}_{kind}_lo"], row[f"{k}_{kind}_hi"] = lo, hi
                    rows.append(row)
            summary[f"{fn}|{s}"] = res
            print(fn, s, {m: round(res["methods"][m]["matched_realised_fpr"]["nullval"]["0.01"]["sens"], 4) for m in D},
                  {m: round(res["methods"][m]["matched_realised_fpr"]["nullrev"]["0.01"]["sens"], 4) for m in D}, flush=True)
    meta = dict(command="PYTHONPATH=.. ../.env/bin/python y1_fpr_curves.py " + " ".join(sys.argv[1:]), B=B, block_bp=BLOCK,
                alphas=ALPHAS.tolist(), targets=TARGETS, calibration="nullc per-length (1-alpha) quantile, method=higher",
                note="matched sens = linear interpolation of sens vs realised FPR along the nullc-calibrated alpha grid")
    (OUT / "y1_fpr_curves.json").write_text(json.dumps({"meta": meta, "results": summary}, indent=1))
    with open(OUT / "y1_fpr_curves.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
