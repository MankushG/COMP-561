"""Evaluate frozen companion scorers on fresh 50-bp sim3 queries.

The original
per-method composition fits and shuffled calibration thresholds are reused.
"""
import argparse
import csv
import json
import multiprocessing as mp
import time
import numpy as np
import postfreeze_burst as burst
from probalign import metric

OUT = burst.tc.RES / "team" / "postfreeze_sim3"


def simulate(confirm=False):
    with np.load(burst.root / "calibration.npz") as saved:
        coef, nominal = saved["coefficients"], saved["thresholds"]
        cal, test = saved["cal"], saved["test"]
    burst.rng = np.random.default_rng(5613212 if confirm else 5613208)
    groups = [("cal_reversed", "reversed", cal, 3000),
              ("reversed", "reversed", test, 3000), ("shuffled", "shuffled", test, 2000),
              ("uncertain_indel", "uncertain_indel", test, 2000), ("intact", "intact", test, 1000)]
    output = OUT
    if confirm:
        output = OUT / "confirmation"
        output.mkdir(exist_ok=True)
        groups = [g for g in groups if g[0] != "cal_reversed"]
        with (OUT / "paired.csv").open() as previous:
            by_method = {name: [] for name in ("v9", "forward", "joint")}
            for row in csv.DictReader(previous):
                if row["group"] == "cal_reversed":
                    by_method[row["method"]].append(float(row["adjusted_score"]))
        locked_threshold = np.quantile(list(by_method.values()), .99, axis=1, method="higher")
    with mp.get_context("fork").Pool(4) as pool, (output / "paired.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["group", "index", "method", "adjusted_score", "placement_credit"])
        arrays = {}
        for group, kind, intervals, n in groups:
            queries = list(burst.queries(intervals, kind, n))
            rows = list(pool.imap(burst.work, queries, chunksize=12))
            _, features, scores, credit, _ = map(np.array, zip(*rows))
            scores -= features @ coef
            if kind in ("reversed", "shuffled"):
                credit[:] = 1
            arrays[group] = scores, credit
            for i in range(n):
                for j, name in enumerate(("v9", "forward", "joint")):
                    writer.writerow([group, i, name, scores[i,j], credit[i,j]])
            f.flush()
            print("scored", group, n, flush=True)
    if not confirm:
        locked_threshold = np.quantile(arrays["cal_reversed"][0], .99, axis=0, method="higher")
    thresholds = {
        "nominal": nominal,
        "independent_reversed": locked_threshold,
        "matched_observed": np.quantile(arrays["reversed"][0], .99, axis=0, method="higher"),
    }
    summary = {}
    for name, threshold in thresholds.items():
        summary[name] = {k: ((scores > threshold)*credit).sum(0).tolist()
                         for k,(scores,credit) in arrays.items()}
    (output / "sensitivity.json").write_text(json.dumps(summary, indent=2))
    print(summary, flush=True)


def timing(seed):
    burst.rng = np.random.default_rng(seed)
    family = burst.fam
    original = burst.tc.v9(family)
    optimized = burst.tc.v9(family, fast_sim3=True)
    lengths, thresholds, _ = burst.tc.calibrate("v9 (Bayesian clip + Markov burst + banded)",
                                                burst.tc.v9, family, owner="final4")
    cutoff = metric.threshold_for(50, lengths, thresholds)
    iv = burst.tc.allowed_intervals()
    original(burst.seq50)
    optimized(burst.seq50)
    rows = []
    for kind in ("intact", "uncertain_indel", "shuffled", "reversed"):
        for i, (_, q, _) in enumerate(burst.queries(iv,kind,250)):
            times, calls, margins = {}, {}, {}
            methods = [("v9", original), ("fast", optimized)]
            if i % 2 == 0:
                methods.reverse()
            for label, search in methods:
                start = time.perf_counter()
                hits = search(q)
                times[label] = time.perf_counter()-start
                best = max(hits["score"], default=-np.inf)
                margins[label] = best-cutoff
                calls[label] = {(h["gstart"],h["gend"],h["strand"]) for h in hits
                                if h["score"] > cutoff and h["score"] >= best-1e-9}
            rows.append((kind,i,margins["v9"],margins["fast"],int(calls["v9"]!=calls["fast"]),times["v9"],times["fast"]))
    with (OUT / f"timing_{seed}.csv").open("w") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow("kind index baseline_margin optimized_margin changed baseline_seconds optimized_seconds".split())
        wr.writerows(rows)
    print("decision changes", sum(row[4] for row in rows), "median seconds",
          np.median([row[-2:] for row in rows],axis=0), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--timing-seed", type=int)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    if args.timing_seed is None:
        simulate(args.confirm)
    else:
        timing(args.timing_seed)
