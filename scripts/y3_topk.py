"""Top-k placement recall (k = 1, 3, 5, 10) from y1_scores.py dumps, with no threshold and with the 1%-FPR gate
(query reported only if its best score passes the nullc threshold). Correct = evaluate.is_correct; ties broken at random
(expected credit). CI: Wilson; v9 minus other: genomic-block (3 kb) bootstrap."""
import csv, json, sys
import numpy as np
from probalign import evaluate as ev, metric
from common import RES
import team_common as tc
from y1_fpr_curves import load_null, BLOCK

SC = RES / "team" / "eval2" / "scores"
B = 2000


def main():
    meths = sys.argv[1:] or ["v9", "blast", "v7", "control"]
    F = tc.families()
    out, rows = {}, []
    for fn, fam in F.items():
        for w, s in enumerate(fam["sets"]):
            R = {}
            for m in meths:
                f = SC / f"{m}__{s}.npz"
                if not f.exists():
                    continue
                z = np.load(f)
                nc = load_null(m, fam, "nullc")
                tops = {}
                for t, L in zip(nc["top"], nc["length"]):
                    tops.setdefault(int(L), []).append(t)
                Ls, th = metric.calibrate_thresholds(tops, 0.01)
                gate = z["top"] > np.array([metric.threshold_for(L, Ls, th) for L in z["length"]])
                R[m] = dict(raw=z["topk"], gated=z["topk"] * gate[:, None], ks=z["ks"], start=z["start"],
                            top1_evaluator=z["cred"] * gate)
            if not R:
                continue
            blk = next(iter(R.values()))["start"] // BLOCK
            u, inv = np.unique(blk, return_inverse=True)
            members = [np.nonzero(inv == k)[0] for k in range(len(u))]
            rng = np.random.default_rng(561)
            boots = [np.concatenate([members[k] for k in rng.integers(0, len(u), len(u))]) for _ in range(B)]
            res = {}
            for m, r in R.items():
                ks = r["ks"].tolist()
                res[m] = {"n": len(r["start"]), "top1_evaluator_rule_at_1pct": float(r["top1_evaluator"].mean())}
                for mode in ("raw", "gated"):
                    X = r[mode]
                    res[m][mode] = {}
                    for j, k in enumerate(ks):
                        e = dict(recall=float(X[:, j].mean()), ci_wilson=ev.wilson_ci(X[:, j].sum(), len(X)))
                        if m != "v9" and "v9" in R:
                            d = R["v9"][mode][:, j] - X[:, j]
                            bs = np.array([d[i].mean() for i in boots])
                            e["v9_minus_this"] = float(d.mean())
                            e["v9_minus_this_ci_block"] = np.percentile(bs, [2.5, 97.5]).tolist()
                            e["mcnemar_v9_vs_this_binarised"] = ev.mcnemar(R["v9"][mode][:, j] > 0.5, X[:, j] > 0.5)
                        res[m][mode][f"top{k}"] = e
                        rows.append(dict(family=fn, set=s, split="dev" if w == 0 else "val", method=m, gate=mode, k=k,
                                         recall=e["recall"], lo=e["ci_wilson"][0], hi=e["ci_wilson"][1], n=len(X)))
            out[f"{fn}|{s}"] = res
            print(fn, s, {m: [round(res[m]["gated"][f"top{k}"]["recall"], 4) for k in (1, 3, 5, 10)] for m in res}, flush=True)
    meta = dict(command="PYTHONPATH=.. ../.env/bin/python y3_topk.py " + " ".join(sys.argv[1:]), B=B, block_bp=BLOCK,
                note="raw = all returned hits ranked by score; gated = same, but zero unless the best score passes the "
                     "1% nullc threshold. top-1 here uses exact random tie-breaking; top1_evaluator_rule_at_1pct is the "
                     "frozen metric (1/t credit) for reference.")
    (RES / "team" / "eval2" / "y3_topk.json").write_text(json.dumps({"meta": meta, "results": out}, indent=1))
    with open(RES / "team" / "eval2" / "y3_topk.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
