"""Time the current engine against the pre-change SW kernels in a reference checkout."""
import argparse
import csv
import importlib.util
import sys
import time
from pathlib import Path
import numpy as np
from probalign import search, sw, metric
from pilot_speech_background import filler_search, human_family
from pilot_rank_fusion import key
from r1_real_human import human_query_sets
from r2_real_human_chimera import junction_query_set
import team_common as tc


def reference_kernels(root):
    spec = importlib.util.spec_from_file_location("v9_reference",root/"probalign/__init__.py")
    package = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = package
    spec.loader.exec_module(package)
    from v9_reference import sw as original
    return original


def run(reference):
    old = reference_kernels(reference)
    out = tc.RES / "team/shared_search"
    out.mkdir(exist_ok=True)
    family = human_family()
    baseline = tc.v9(family)
    filler = filler_search(family)
    lengths,thresholds,_ = tc.calibrate("v9 (real-estimated)",tc.v9,family,owner="real_human")
    shared = tc.v9_human_placements()
    def frozen(q):
        h = baseline(q)
        if not len(h) or h["score"].max() <= metric.threshold_for(len(q),lengths,thresholds):
            return h[:0]
        best = h[h["score"] >= h["score"].max()-1e-9]
        if np.max(best["qend"]-best["qstart"]) >= .8*len(q):
            return best
        peer = {key(hit):hit["score"] for hit in filler(q)}
        h["score"] = .5*(h["score"]+np.array([peer[key(hit)] for hit in h]))
        return h[h["score"] >= h["score"].max()-1e-9]

    rng = np.random.default_rng(5613273)
    def bench(group, qs, before, after, wr):
        times = []
        for i,q in enumerate(qs):
            row,outputs = [0.,0.],[None,None]
            for j in ((0,1) if i%2 else (1,0)):
                kernel = (old,sw)[j]
                search.sw_align,search.sw_align_banded = kernel.sw_align,kernel.sw_align_banded
                start = time.perf_counter()
                outputs[j] = (before,after)[j](q)
                row[j] = (time.perf_counter()-start)*1000
            for field in outputs[0].dtype.names:
                np.testing.assert_array_equal(outputs[0][field],outputs[1][field])
            if i >= 8:
                wr.writerow([group,i-8,len(q),*row])
                times.append(row)
        search.sw_align,search.sw_align_banded = sw.sw_align,sw.sw_align_banded
        print(group,"median ms",np.median(times,axis=0),flush=True)

    with (out/"timing.csv").open("w") as f:
        wr = csv.writer(f,lineterminator="\n")
        wr.writerow(["group","index","length","original_ms","current_ms"])
        for name,ds in [("intact",human_query_sets()[-1]),("junction",junction_query_set()[0])]:
            indices = rng.choice(len(ds["queries"]),408,replace=False)
            bench(name,[ds["queries"][i] for i in indices],frozen,shared,wr)
        for name,fam in tc.families().items():
            qs = tc.qset(fam["sets"][1])["queries"]
            fn = tc.v9(fam)
            bench(name,[qs[i] for i in rng.choice(len(qs),308,replace=False)],fn,fn,wr)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("reference",type=Path,help="checkout containing the original local DP kernels")
    run(parser.parse_args().reference.resolve())
