"""Fit a pairwise locus ranker on development junctions and test on disjoint coordinates."""
import csv
import json

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from loop_common import parallel_run
from pilot_rank_fusion import fresh_draw
from pilot_speech_background import background_correction, filler_candidate_scores, human_family
from probalign import evaluate, genome, metric
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
import team_common as tc


FEATURES = ("v9_bits", "filler_bits", "local_bits_per_base", "query_coverage",
            "distance_to_query_end", "ancestral_confidence", "core_copy_number", "flanking_copy_number")
OUT = tc.RES / "team" / "junction_ranker"


def reference_copy_profile(seq, k=11):
    """Prefix sums of log2 strand-canonical word abundance, indexed by word start."""
    def words(sequence):
        keys = np.zeros(len(sequence)-k+1, dtype=np.int64)
        for j in range(k):
            keys = 4*keys + sequence[j:j+len(keys)]
        return keys

    canonical = np.minimum(words(seq), words(genome.revcomp(seq))[::-1])
    counts = np.bincount(canonical, minlength=4**k)
    def end_novelty(q):
        keys = np.minimum(words(q), words(genome.revcomp(q))[::-1])
        # The least reference-like end may be a nonhomologous flank.
        n = min(len(keys), 22)
        return max(np.mean(counts[keys[:n]] == 0), np.mean(counts[keys[-n:]] == 0))
    return np.r_[0., np.cumsum(np.log2(counts[canonical]))], end_novelty


def features():
    family = human_family()
    model = tc.v9(family).__self__
    ls, th, _ = tc.calibrate("v9 (real-estimated)", tc.v9, family, owner="real_human")
    seq, conf = tc.load()
    copy, end_novelty = reference_copy_profile(seq)
    matrix = np.tile(model.base.pick(50).S,(1,5)) + background_correction()

    def average_copy(start, stop):
        start = min(max(0,start),len(copy)-2)
        end = min(max(start+1,stop-10),len(copy)-1)
        return (copy[end]-copy[start])/(end-start)

    def extract(q):
        q = np.ascontiguousarray(q, dtype=np.uint8)
        engine = model.base.pick(len(q))
        hits, info = engine.search(q,return_info=True)
        if not len(hits):
            return hits, None
        adjustment = model.predict(q)
        hits["score"] -= adjustment
        if hits["score"].max() <= metric.threshold_for(len(q),ls,th):
            return hits[:0], None
        top = hits[hits["score"] >= hits["score"].max()-1e-9]
        if len(hits) == 1 or np.max(top["qend"]-top["qstart"]) >= .8*len(q):
            return top, None
        filler = filler_candidate_scores(q,hits,engine,matrix,adjustment)
        rows = []
        for hit, local, peer in zip(hits,info["local_scores"],filler):
            a,b = hit["gstart"], hit["gend"]
            lo,hi = hit["qstart"], hit["qend"]
            rows.append([hit["score"],peer,local/max(1,hi-lo),(hi-lo)/len(q),
                         min(lo,len(q)-hi)/len(q),conf[a:b].mean(),average_copy(a,b),
                         .5*(average_copy(a-40,a)+average_copy(b,b+40))])
        x = np.asarray(rows)
        novelty = end_novelty(q) if len(q) >= 11 else 0.
        return hits,np.column_stack((x,novelty*x))
    return extract


def placement_search():
    """Place queries with the saved mixed-domain ranker and v9 reporting gate."""
    weights = json.loads((OUT / "mixed_weights.json").read_text())
    names = list(FEATURES) + ["end_novelty_x_" + name for name in FEATURES]
    beta = np.array([weights[name] for name in names])
    extract = features()

    def place(q):
        hits, x = extract(q)
        if x is None:
            return hits
        scores = x @ beta
        top = scores >= scores.max() - 1e-9
        result = hits[top]
        result["score"] = scores[top]
        return result

    return place


def fit(rows, columns):
    # Each informative query contributes equal total weight across its pairs.
    differences, weights = [], []
    for hits, x, truth in rows:
        if x is None:
            continue
        ok = np.array([evaluate.is_correct(h["gstart"],h["gend"],h["strand"],*truth) for h in hits])
        if ok.any() and not ok.all():
            x = x[:,columns]
            diff = (x[ok,None,:]-x[None,~ok,:]).reshape(-1,len(columns))
            differences.extend(diff)
            weights.extend([1/len(diff)]*len(diff))
    d, w = np.asarray(differences),np.asarray(weights)
    scale = np.maximum(np.sqrt(np.average(d*d,axis=0,weights=w)),1e-6)
    d /= scale
    def loss(beta):
        logits = d @ beta
        return (w @ np.logaddexp(0,-logits) + .5*(beta @ beta),
                beta - d.T @ (w*expit(-logits)))
    fitted = minimize(loss,np.zeros(len(columns)),jac=True,method="BFGS")
    if not fitted.success:
        raise RuntimeError(fitted.message)
    return fitted.x/scale


def dataset(ds, run, training=False):
    indices = np.arange(len(ds["queries"]))
    if training:
        allowed = tc.allowed_intervals()
        keep = np.zeros(len(indices),dtype=bool)
        for a,b in allowed:
            keep |= (ds["start"] >= a) & (ds["end"] <= b)
        indices = indices[keep]
    result = run([ds["queries"][i] for i in indices])
    return [(hits,x,tuple(ds[k][i] for k in ("start","end","strand")))
            for i,(hits,x) in zip(indices,result)]


def main():
    OUT.mkdir(exist_ok=True)
    _,_,_,early,late = human_query_sets()
    train_junction = junction_query_set(0,300000)[0]
    run = parallel_run(features(),4)
    train = dataset(early,run,True) + dataset(train_junction,run,True)
    cols = np.arange(len(FEATURES))
    beta = fit(train,cols)
    (OUT/"weights.json").write_text(json.dumps(dict(zip(FEATURES,beta)),indent=2)+"\n")
    print("fit",len(train),"training queries",flush=True)
    # Train a second model to handle both real insertion flanks and random flanks.
    # Synthetic training origins are disjoint from the simulated evaluation interval.
    iv = [(a,min(b,300000)) for a,b in tc.allowed_intervals() if a < 300000]
    for simulated in fresh_draw(seed=5613274,iv=iv).values():
        train.extend(dataset(simulated,run))
    all_columns = np.arange(2*len(FEATURES))
    mixed = fit(train,all_columns)
    ablation_columns = np.array([i for i in all_columns if i % len(FEATURES) < 5])
    ablation = fit(train,ablation_columns)
    extended = list(FEATURES) + ["end_novelty_x_" + name for name in FEATURES]
    (OUT/"mixed_weights.json").write_text(json.dumps(dict(zip(extended,mixed)),indent=2)+"\n")
    test_junction = junction_query_set()[0]
    sets = {"human_junction":test_junction,"human_intact":late,**fresh_draw()}
    sets["alternate_junction"] = junction_query_set(configs=[(35,45),(55,35),(55,85),(75,45)])[0]
    for name, ds in fresh_draw(seed=5613275).items():
        sets["fresh_" + name] = ds
    summary = {}
    with (OUT/"paired.csv").open("w") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["group","index","event","v9","fusion","learned","mixed","without_reference_context"])
        for name,ds in sets.items():
            credits = []
            for i,(h,x,truth) in enumerate(dataset(ds,run)):
                winners = [h]*5
                if x is not None:
                    scores = [x[:,0], x[:,:2].mean(1), x[:,cols] @ beta, x @ mixed, x[:,ablation_columns] @ ablation]
                    winners = [h[v >= v.max()-1e-9] for v in scores]
                row = [evaluate.score_query(w,*truth)["top1"] for w in winners]
                writer.writerow([name,i,ds["event"][i] if "event" in ds else "",*row])
                credits.append(row)
            f.flush()
            arr = np.array(credits)
            entry = dict(n=len(arr),totals=arr.sum(0).tolist(),
                         wins=(arr>arr[:,0,None]).sum(0).tolist(),
                         losses=(arr<arr[:,0,None]).sum(0).tolist())
            if "event" in ds:
                _,group = np.unique(ds["event"],return_inverse=True)
                counts = np.bincount(group)
                diff = np.bincount(group,weights=arr[:,2]-arr[:,0])
                draws = np.random.default_rng(5613272).integers(len(counts),size=(10000,len(counts)))
                entry["paired_interval_points"] = np.quantile(
                    100*diff[draws].sum(1)/counts[draws].sum(1),[.025,.975]).tolist()
                mixed_diff = np.bincount(group,weights=arr[:,3]-arr[:,0])
                entry["mixed_interval_points"] = np.quantile(
                    100*mixed_diff[draws].sum(1)/counts[draws].sum(1),[.025,.975]).tolist()
            summary[name] = entry
            print(name,entry,flush=True)
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__ == "__main__":
    main()
