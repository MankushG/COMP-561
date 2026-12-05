"""Test score fusion on accepted v9 candidates with a fixed reporting threshold."""
import csv
import json

import numpy as np
from probalign import evaluate, metric, regions, simulate
from pilot_speech_background import filler_search, human_family
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
from loop_common import parallel_run
import team_common as tc


def key(hit):
    return tuple(int(hit[k]) for k in ("gstart", "gend", "qstart", "qend", "strand"))


def build():
    family = human_family()
    baseline = tc.v9(family)
    filler = filler_search(family)
    lengths, thresholds, _ = tc.calibrate("v9 (real-estimated)", tc.v9, family, owner="real_human")

    def score(q):
        h = baseline(q)
        cutoff = metric.threshold_for(len(q), lengths, thresholds)
        if not len(h) or h["score"].max() <= cutoff:
            return h[:0], h[:0], h[:0], h[:0]
        old = h[h["score"] >= h["score"].max() - 1e-9]
        # Fixed rule: if the winning local alignment spans at least 80% of the
        # query, keep its placement. Evaluate unconditional fusion as an ablation.
        covered = np.max(old["qend"] - old["qstart"]) >= .8 * len(q)
        peer = {key(hit): hit["score"] for hit in filler(q)}
        assert len(peer) == len(h)
        combined = h.copy()
        combined["score"] = .5 * (h["score"] + np.array([peer[key(hit)] for hit in h]))
        winners = combined[combined["score"] >= combined["score"].max()-1e-9]
        crop_pick = old
        if not covered and len(q) >= 80:
            margin = old["score"].max() - cutoff
            crop_cutoff = metric.threshold_for(32, lengths, thresholds)
            # Compare two fixed end views. Require a unique winner and a
            # one-bit advantage over the whole-query margin before switching.
            for part in (q[:32], q[-32:]):
                cropped = baseline(part)
                if not len(cropped):
                    continue
                top = cropped["score"].max()
                view = cropped[cropped["score"] >= top - 1e-9]
                advantage = top - crop_cutoff - 1.
                if len(view) == 1 and advantage > margin:
                    crop_pick, margin = view, advantage
        return old, old if covered else winners, winners, crop_pick

    return score


def fresh_draw(seed=5613251, iv=None):
    seq, conf = tc.load()
    if iv is None:
        iv = [(max(a,300000), b) for a,b in tc.allowed_intervals() if b > 300000]
    rng = np.random.default_rng(seed)
    datasets = {}
    for kind in ("sim_intact", "sim_partial"):
        qs, truths = [], []
        for i in range(1600):
            core, flank = [(50,50),(40,60),(40,100),(60,100)][i%4]
            length = core if kind == "sim_partial" else (30,50,100,200)[i%4]
            region = regions.sample_interval(iv, length, rng)
            d = simulate.simulate_queries(seq,conf,1,length,rng,region,mu=.1)
            q = d["queries"][0]
            if kind == "sim_partial":
                extra = rng.integers(4,size=flank,dtype=np.uint8)
                q = np.r_[extra,q] if rng.random()<.5 else np.r_[q,extra]
            qs.append(q)
            truths.append(tuple(d[k][0] for k in ("start","end","strand")))
        datasets[kind] = dict(queries=qs, **dict(zip(("start","end","strand"),zip(*truths))))
    return datasets


def main(other_region=False):
    out = tc.RES / "team" / "rank_fusion"
    if other_region:
        out = out / "other_region"
    out.mkdir(parents=True, exist_ok=True)
    if other_region:
        sets = {"human_intact": human_query_sets()[-2],
                "human_junction": junction_query_set(0, 300000)[0]}
    else:
        sets = {"human_intact": human_query_sets()[-1], "human_junction": junction_query_set()[0]}
        sets.update(fresh_draw())
    search = build()
    summary = {}
    with (out / "paired.csv").open("w") as f:
        wr = csv.writer(f,lineterminator="\n")
        wr.writerow(["group","index","event","v9","partial_only","always_fuse","end_crops"])
        for name, ds in sets.items():
            reports = parallel_run(search,4)(ds["queries"])
            rows = []
            for i, hits in enumerate(reports):
                truth = tuple(ds[k][i] for k in ("start","end","strand"))
                credits = [evaluate.score_query(x,*truth)["top1"] for x in hits]
                rows.append(credits)
                wr.writerow([name,i,ds["event"][i] if "event" in ds else "",*credits])
            f.flush()
            arr = np.asarray(rows)
            summary[name] = dict(n=len(arr), totals=arr.sum(axis=0).tolist(),
                                 wins=(arr > arr[:,0,None]).sum(0).tolist(),
                                 losses=(arr < arr[:,0,None]).sum(0).tolist())
            if name == "human_junction":
                _, event = np.unique(ds["event"],return_inverse=True)
                counts = np.bincount(event)
                weight = np.bincount(event,weights=arr[:,1]-arr[:,0])
                draws = np.random.default_rng(5613252).integers(len(counts),size=(10000,len(counts)))
                summary[name]["partial_only_ci_points"] = np.quantile(
                    100*weight[draws].sum(1)/counts[draws].sum(1),[.025,.975]).tolist()
            print(name,summary[name],flush=True)
    (out / "summary.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--other-region", action="store_true")
    main(parser.parse_args().other_region)
