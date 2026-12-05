"""Paired single-process timing of only the frozen partial-only fusion rule."""
import csv
import time
import numpy as np
from pilot_rank_fusion import key
from pilot_speech_background import filler_search, human_family
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
from probalign import metric, evaluate
import team_common as tc


def main():
    sets = [("human_intact", human_query_sets()[-1]), ("human_junction", junction_query_set()[0])]
    rng = np.random.default_rng(5613261)
    family = human_family()
    baseline = tc.v9(family)
    filler = filler_search(family)
    lengths, thresholds, _ = tc.calibrate("v9 (real-estimated)", tc.v9, family, owner="real_human")
    def run(q, fuse):
        h = baseline(q)
        if not len(h) or h["score"].max() <= metric.threshold_for(len(q), lengths, thresholds):
            return h[:0], False
        top = h[h["score"] >= h["score"].max()-1e-9]
        if not fuse or np.max(top["qend"]-top["qstart"]) >= .8*len(q):
            return top, False
        peer = {key(x): x["score"] for x in filler(q)}
        h["score"] = .5*(h["score"] + np.array([peer[key(x)] for x in h]))
        return h[h["score"] >= h["score"].max()-1e-9], True

    out = tc.RES / "team/rank_fusion"
    with (out / "paired.csv").open() as f:
        prior = {(r["group"],int(r["index"])):r for r in csv.DictReader(f)}
    with (out / "timing.csv").open("w") as f:
        wr = csv.writer(f,lineterminator="\n")
        wr.writerow(["group","index","v9_ms","fusion_ms","reranked"])
        for name, ds in sets:
            times = []
            for q in ds["queries"][:10]:
                run(q,True)
            for n,i in enumerate(rng.choice(len(ds["queries"]),400,replace=False)):
                q = ds["queries"][i]
                row = [0.,0.]
                for fuse in ((True,False) if n%2 else (False,True)):
                    start = time.perf_counter()
                    hits, switched = run(q,fuse)
                    row[int(fuse)] = (time.perf_counter()-start)*1000
                    if fuse:
                        active = switched
                    truth = tuple(ds[k][i] for k in ("start","end","strand"))
                    assert evaluate.score_query(hits,*truth)["top1"] == float(prior[name,i]["partial_only" if fuse else "v9"])
                wr.writerow([name,i,*row,int(active)])
                times.append(row)
            print(name,"median and mean ms",np.median(times,0),np.mean(times,0),flush=True)

if __name__ == "__main__":
    main()
