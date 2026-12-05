"""First-order filler background for v9's human chr22 glocal candidate scores."""
import csv
import json

import numpy as np

from probalign import evaluate, genome, sw
from loop_common import parallel_run
from postfreeze_human import OUT as BASE
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
import team_common as tc


def background_correction():
    seq, _ = tc.load()
    counts = np.ones((4, 4))
    for start, stop in tc.allowed_intervals():
        # The human evaluation starts at ancestral coordinate 300,000.
        segment = seq[start:min(stop, 300000)]
        for strand in (segment, genome.revcomp(segment)):
            pairs = 4 * strand[:-1] + strand[1:]
            counts += np.bincount(pairs, minlength=16).reshape(4, 4)
    transitions = counts / counts.sum(axis=1, keepdims=True)
    first = counts.sum(axis=0) / counts.sum()
    return np.log2(0.25 / np.r_[transitions.ravel(), first]).astype(np.float32)


def context_codes(q):
    codes = q.copy()
    codes[0] += 16
    codes[1:] += 4 * q[:-1]
    return codes


def human_family():
    est = json.loads((tc.RES / "team/diag/r1_real_human.json").read_text())["estimates"]
    scheme = f"evo:kappa={est['kappa_hat']:.2f},cpg={est['cpg_hat']:.2f}"
    return dict(scheme=scheme, burst_alpha=0.0)


def filler_candidate_scores(q, hits, engine, scores, adjustment):
    """Score the supplied candidate windows in their input order."""
    forward, reverse = context_codes(q), context_codes(genome.revcomp(q))
    result = np.empty(len(hits))
    clip = engine.rescore_clip(len(q))
    for i, h in enumerate(hits):
        pad = len(q) - h["qend"] + h["qstart"] + engine.rescore_pad
        window = scores[max(0, h["gstart"] - pad):min(len(scores), h["gend"] + pad)]
        codes = forward if h["strand"] == 1 else reverse
        result[i] = sw.glocal_clip_window(window, codes, engine.rescore_go, engine.ge, clip) - adjustment
    return result


def filler_search(family):
    model = tc.v9(family).__self__
    base = model.base
    scores = np.tile(base.pick(50).S, (1, 5)) + background_correction()
    for _, searcher in base.table:
        searcher.rescore = None

    def search(q):
        engine = base.pick(len(q))
        hits = engine.search(q)[:engine.rescore_top].copy()
        hits["score"] = filler_candidate_scores(q, hits, engine, scores, model.predict(q))
        return hits

    return search


def main():
    intact = human_query_sets()[-1]
    junction = junction_query_set()[0]
    search = filler_search(human_family())
    rng = np.random.default_rng(5613207)
    qs = intact["queries"] + junction["queries"]
    sets = {"reversed": {"queries": [q[::-1].copy() for q in qs]},
            "shuffled": {"queries": [rng.permutation(q) for q in qs]},
            "intact": intact, "junction": junction}
    records = {}
    for kind, ds in sets.items():
        with (BASE / f"{kind}.csv").open() as f:
            prior = list(csv.DictReader(f))
        hits = parallel_run(search, 4)(ds["queries"])
        margins = []
        credits = []
        for i, (h, row) in enumerate(zip(hits, prior, strict=True)):
            top = max(h["score"], default=-np.inf)
            margins.append(top - float(row["v9_threshold"]))
            if kind in ("intact","junction"):
                tied = h[h["score"] >= top - 1e-9]
                credits.append(evaluate.score_query(tied, ds["start"][i], ds["end"][i], ds["strand"][i])["top1"])
            else:
                credits.append(1.)
        records[kind] = np.array(margins), np.array(credits), prior
        print("scored",kind,len(hits),flush=True)
    # A descriptive comparison at X10's observed 46/3012 reversed-control point.
    target = sum(int(float(r["selective_credit"])) for r in records["reversed"][2])
    threshold = np.sort(records["reversed"][0])[-target-1]
    def v9_margin(row):
        return float(row["v9_score"]) - float(row["v9_threshold"])

    v9_cutoff = sorted(map(v9_margin, records["reversed"][2]))[-target-1]
    # Tightening the original threshold preserves the saved top-hit credit.
    assert v9_cutoff >= 0
    output = {}
    for kind,(margins,credit,prior) in records.items():
        output[kind] = dict(filler=float(credit[margins>threshold].sum()),
                            v9=sum(float(r["v9_credit"]) for r in prior if v9_margin(r) > v9_cutoff),
                            selective=sum(float(r["selective_credit"]) for r in prior), n=len(prior))
    output["v9_margin_cutoff"] = v9_cutoff
    output["margin_cutoff"] = float(threshold)
    path = tc.RES / "team/diag/pilot_speech_background.json"
    path.write_text(json.dumps(output,indent=2) + "\n")
    print(output,flush=True)


def confirm(uniform_flank=False):
    from probalign import metric, regions, simulate

    pilot = json.loads((tc.RES / "team/diag/pilot_speech_background.json").read_text())
    family = human_family()
    lengths, thresholds, _ = tc.calibrate("v9 (real-estimated)", tc.v9, family, owner="real_human")
    seq, conf = tc.load()
    intervals = [(max(a, 300000), b) for a, b in tc.allowed_intervals() if b > 300000]
    rng = np.random.default_rng(5613221)
    flank_rng = np.random.default_rng(5613222)
    queries, truths, groups = [], [], []
    for i in range(800):
        core, flank = [(50, 50), (40, 60), (40, 100), (60, 100)][i % 4]
        for group in ("partial", "intact", "reversed", "shuffled"):
            length = core if group == "partial" else (30, 50, 100, 200)[i % 4]
            region = regions.sample_interval(intervals, length, rng)
            sample = simulate.simulate_queries(seq, conf, 1, length, rng, region, mu=.1)
            q = sample["queries"][0]
            if group == "partial":
                region = regions.sample_interval(intervals, flank, rng)
                p = rng.integers(region[0], region[1]-flank+1)
                extra = flank_rng.integers(4, size=flank, dtype=np.uint8) if uniform_flank else seq[p:p+flank]
                q = np.r_[q, extra] if rng.random() < .5 else np.r_[extra, q]
            truth = tuple(sample[k][0] for k in ("start","end","strand"))
            if group in ("shuffled","reversed"):
                truth = None
                q = rng.permutation(q) if group == "shuffled" else q[::-1].copy()
            queries.append(q)
            truths.append(truth)
            groups.append(group)
    result = {}
    for label, search, offset in [("v9", tc.v9(family), pilot["v9_margin_cutoff"]),
                                  ("filler", filler_search(family), pilot["margin_cutoff"])]:
        totals = dict.fromkeys(groups, 0.)
        for q, truth, group, h in zip(queries, truths, groups, parallel_run(search,4)(queries)):
            top = max(h["score"], default=-np.inf)
            if top > metric.threshold_for(len(q),lengths,thresholds) + offset:
                tied = h[h["score"] >= top-1e-9]
                totals[group] += 1 if truth is None else evaluate.score_query(tied,*truth)["top1"]
        result[label] = totals
    result["n_per_group"] = 800
    name = "pilot_speech_uniform.json" if uniform_flank else "pilot_speech_confirmation.json"
    (tc.RES / "team/diag" / name).write_text(json.dumps(result,indent=2)+"\n")
    print(result)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--uniform-flank", action="store_true")
    args = parser.parse_args()
    if args.confirm:
        confirm(args.uniform_flank)
    else:
        main()
