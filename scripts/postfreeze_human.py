"""Paired transfer test of the previously fixed selective X10 decision rule."""
import csv
import json
import numpy as np
from probalign import metric
from probalign.combine import min_window_dent
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
from x10_compclip import mk_compclip
import team_common as tc

OUT = tc.RES / "team" / "postfreeze_human"


def main():
    OUT.mkdir(exist_ok=True)
    intact = human_query_sets()[-1]
    junction, _, _ = junction_query_set()
    prior = tc.RES / "team" / "diag"
    r1 = json.loads((prior / "r1_real_human.json").read_text())
    r2 = json.loads((prior / "r2_real_human_chimera.json").read_text())
    est = r1["estimates"]
    fam = dict(scheme=f"evo:kappa={est['kappa_hat']:.2f},cpg={est['cpg_hat']:.2f}",
               burst_alpha=est["alpha_used"])
    refs = [r1["methods"]["v9 (real-estimated)"]["sens"], r2["methods"]["v9 (Bayesian clip)"]["sens"]]
    rng = np.random.default_rng(5613207)
    queries = intact["queries"] + junction["queries"]
    sets = [("intact", intact), ("junction", junction)]
    for kind in ("reversed", "shuffled"):
        controls = [q[::-1].copy() if kind == "reversed" else rng.permutation(q) for q in queries]
        sets.append((kind, {"queries": controls}))
    data = {}
    for label, fac, owner, name in [
            ("v9", tc.v9, "real_human", "v9 (real-estimated)"),
            ("x10", mk_compclip(), "postfreeze_human", "x10")]:
        lengths, thresholds, runner = tc.calibrate(name, fac, fam, owner=owner)
        runner = runner or tc._runner(fac, fam, False)
        for i, (kind, ds) in enumerate(sets):
            qs = ds["queries"]
            eligible = np.array([len(q) >= 100 and min_window_dent(q, 20) < 2.4 for q in qs])
            subset = np.arange(len(qs)) if label == "v9" else np.flatnonzero(eligible)
            if label == "v9":
                scores = np.full(len(qs), -np.inf)
                credit = np.zeros(len(qs))
                cutoff = np.zeros(len(qs))
            else:
                scores, credit, cutoff = (v.copy() for v in data[kind]["v9"])
            h = runner([qs[j] for j in subset])
            qsub = [qs[j] for j in subset]
            scores[subset] = [max(z["score"], default=-np.inf) for z in h]
            cutoff[subset] = [metric.threshold_for(len(q), lengths, thresholds) for q in qsub]
            if i < 2:
                truth = {k: ds[k][subset] for k in ("start", "end", "strand")}
                credit[subset] = metric.sensitivity_at_fpr(h, qsub, truth, lengths, thresholds)
            else:
                credit[subset] = scores[subset] > cutoff[subset]
            if label == "v9" and i < 2:
                assert np.isclose(credit.mean(), refs[i]), (kind, credit.mean(), refs[i])
            data.setdefault(kind, {})[label] = scores, credit, cutoff
            print(kind, label, "credit", credit.sum(), "/", len(qs), flush=True)
            if label == "v9":
                continue
            base, old, old_cut = data[kind]["v9"]
            with (OUT / f"{kind}.csv").open("w") as f:
                wr = csv.writer(f, lineterminator="\n")
                wr.writerow("index length eligible core event junction v9_score selective_score v9_threshold selective_threshold v9_credit selective_credit".split())
                for j, q in enumerate(qs):
                    meta = [ds[k][j] if k in ds else "" for k in ("core","event","junction")]
                    wr.writerow([j,len(q),int(eligible[j]),*meta,base[j],scores[j],old_cut[j],cutoff[j],old[j],credit[j]])
            if kind == "junction":
                _, ids = np.unique(ds["event"], return_inverse=True)
                sums = np.bincount(ids, weights=credit-old)
                counts = np.bincount(ids)
                ix = rng.integers(len(sums), size=(10000,len(sums)))
                ci = np.quantile(sums[ix].sum(1)/counts[ix].sum(1), [.025,.975])
                print("paired event bootstrap", len(sums), ci, flush=True)


if __name__ == "__main__":
    main()
