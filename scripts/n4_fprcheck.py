"""Does the calibrated 1% FPR hold on null queries that were used neither for the null-adjustment regression nor
for threshold calibration? Fresh shuffled-genomic, uniform-random, and reversed-genomic (not complemented) nulls.
v3 (per-length threshold) vs v3 + composition-aware null adjustment (N3)."""
import numpy as np
from probalign import metric
from probalign.combine import NullAdjusted, null_features
from probalign.simulate import random_queries
from common import load, make_searcher, SEEDINGS, RES, save
from loop_common import parallel_run

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(31337)
se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
se.search(np.zeros(40, dtype=np.uint8))
z = np.load(RES / "loop" / "n3_v3x_linear_model.npz")
na = NullAdjusted(se, z["Sbar"], z["Svar"], z["coefs"], z["bins"], null_features)
T = {"v3": (se.search, np.load(RES / "loop" / "v3_glocal+margin__null.npz")), "v3 + null-adjust": (na.search, np.load(RES / "loop" / "v3x_+_null-adjust_(linear)__null.npz"))}
N = 1500
out = {}
segs = {m: [seq[s:s + m] for s in rng.integers(0, cut - m, N)] for m in (30, 50, 100, 200)}
nulls = {"fresh shuffled genomic": {m: [rng.permutation(x) for x in v] for m, v in segs.items()},
         "uniform random": {m: random_queries(N, m, rng) for m in segs},
         "reversed genomic": {m: [np.ascontiguousarray(x[::-1]) for x in v] for m, v in segs.items()}}
for nname, sets in nulls.items():
    for mname, (fn, cal) in T.items():
        row = []
        for m, qs in sets.items():
            row.append(metric.false_positive_rate(parallel_run(fn)(qs), qs, cal["Ls"], cal["th"]))
        out[f"{nname} | {mname}"] = row
        print(f"{nname:24s} {mname:18s} FPR by length 30/50/100/200: " + "  ".join(f"{x:.4f}" for x in row) + f"   mean {np.mean(row):.4f}", flush=True)
save("n4_fprcheck.json", out)
