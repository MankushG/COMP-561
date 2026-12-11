"""Analyse confidence controls (y2_confctl.py): sens@1%FPR with thresholds recalibrated on each variant's own nullc,
realised FPR on nullval/nullrev, paired McNemar vs true confidences, and breakdown by origin-confidence quartile."""
import csv, hashlib, json
import numpy as np
from probalign import evaluate as ev, metric
from common import RES, load
import team_common as tc
from y1_fpr_curves import ALPHAS, curve, at_fpr

D = RES / "team" / "eval2" / "confctl"
VARS = ("true", "mean", "perm0", "perm1", "perm2")


def get(v, s, mk=None):
    f = D / v / "scores" / (f"v9__{s}.npz" if mk is None else f"v9__{s}__{mk}.npz")
    return dict(np.load(f)) if f.exists() else None


def main():
    seq, conf = load()
    F = tc.families()
    out, rows = {}, []
    for fn, fam in F.items():
        mk = hashlib.md5(f"{fam['scheme']}|ba={fam['burst_alpha']}".encode()).hexdigest()[:6]
        for s in fam["sets"]:
            res = {}
            sens = {}
            for v in VARS:
                p = get(v, s)
                nl = {ns: get(v, ns, mk) for ns in ("nullc", "nullval", "nullrev")}
                if p is None or any(x is None for x in nl.values()):
                    continue
                tops = {}
                for t, m in zip(nl["nullc"]["top"], nl["nullc"]["length"]):
                    tops.setdefault(int(m), []).append(t)
                Ls, th = metric.calibrate_thresholds(tops, 0.01)
                thr = np.array([metric.threshold_for(L, Ls, th) for L in p["length"]])
                sens[v] = (p["top"] > thr) * p["cred"]
                fpr = {ns: float(np.mean([t > metric.threshold_for(L, Ls, th) for t, L in zip(nl[ns]["top"], nl[ns]["length"])]))
                       for ns in ("nullval", "nullrev")}
                d = {"pos": p, **nl}
                c = curve(d, ALPHAS, {k: np.arange(len(x["top"])) for k, x in d.items()})
                res[v] = dict(sens=float(sens[v].mean()), ci=ev.wilson_ci(sens[v].sum(), len(sens[v])), n=len(sens[v]),
                              raw_top1=float(p["cred"].mean()), fpr=fpr, thresholds=dict(zip(Ls.astype(int).tolist(), th.tolist())),
                              sens_at_realised_1pct={ns: float(at_fpr(c[ns], c["sens"], [0.01])[0]) for ns in ("nullval", "nullrev")})
                if v != "true" and "true" in sens:
                    res[v]["mcnemar_true_vs_this"] = ev.mcnemar(sens["true"], sens[v])
                    res[v]["delta_true_minus_this"] = float(sens["true"].mean() - sens[v].mean())
            if not res:
                continue
            if "true" in sens:
                ref = np.load(RES / "team" / "eval2" / "scores" / f"v9__{s}.npz")
                pt = get("true", s)
                f = np.isfinite(ref["top"]) & np.isfinite(pt["top"])
                rn = {k: np.load(RES / "team" / "eval2" / "scores" / f"v9__nullc__{mk}.npz")[k] for k in ("top", "length")}
                tops = {}
                for t, m in zip(rn["top"], rn["length"]):
                    tops.setdefault(int(m), []).append(t)
                Ls0, th0 = metric.calibrate_thresholds(tops, 0.01)
                s0 = (ref["top"] > np.array([metric.threshold_for(L, Ls0, th0) for L in ref["length"]])) * ref["cred"]
                res["rebuilt_true_vs_frozen_v9"] = dict(
                    max_abs_top_score_diff=float(np.abs(ref["top"][f] - pt["top"][f]).max()),
                    n_hit_presence_differs=int((np.isfinite(ref["top"]) != np.isfinite(pt["top"])).sum()),
                    raw_credit_identical=bool(np.array_equal(ref["cred"], pt["cred"])),
                    frozen_sens=float(s0.mean()), n_sens_differs=int((np.abs(s0 - sens["true"]) > 1e-9).sum()))
            ps = [v for v in ("perm0", "perm1", "perm2") if v in res]
            if ps:
                res["perm_mean_sens"] = float(np.mean([res[v]["sens"] for v in ps]))
            p0 = get(next(iter(sens)), s)
            oc = np.array([conf[a:b].mean() for a, b in zip(p0["start"], p0["end"])])
            edges = np.quantile(oc, [0, .25, .5, .75, 1])
            qi = np.clip(np.searchsorted(edges, oc, side="right") - 1, 0, 3)
            res["quartile_edges"] = edges.tolist()
            res["by_quartile"] = {}
            for q in range(4):
                w = qi == q
                res["by_quartile"][f"Q{q + 1}"] = {v: dict(sens=float(sens[v][w].mean()), n=int(w.sum()),
                                                           **({"mcnemar_true_vs_this": ev.mcnemar(sens["true"][w], sens[v][w])} if v != "true" and "true" in sens else {}))
                                                   for v in sens}
                for v in sens:
                    rows.append(dict(family=fn, set=s, quartile=f"Q{q + 1}", conf_lo=edges[q], conf_hi=edges[q + 1], variant=v,
                                     n=int(w.sum()), sens=float(sens[v][w].mean())))
            out[f"{fn}|{s}"] = res
            print(fn, s, {v: round(res[v]["sens"], 4) for v in sens}, flush=True)
    meta = dict(command="PYTHONPATH=.. ../.env/bin/python y2_analyse.py", variants=VARS,
                perm_seeds={"perm0": 5610, "perm1": 5611, "perm2": 5612},
                note="each variant rebuilt PSSM, index, burst split, KA stats and null model from its confidences; "
                     "thresholds recalibrated at 1% on that variant's nullc; burst_alpha and evo kappa/cpg kept at frozen values")
    (RES / "team" / "eval2" / "y2_confctl.json").write_text(json.dumps({"meta": meta, "results": out}, indent=1, default=float))
    with open(RES / "team" / "eval2" / "y2_confctl_quartiles.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
