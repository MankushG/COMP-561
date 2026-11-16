"""Estimate (kappa, CpG factor) for the sim3 family from train3, exactly as t1_estimate.py did for train2:
align with the Jukes-Cantor v7, keep confident gap-free full-length top hits, count transitions / transversions at
columns with conf >= 0.99 by CpG context. -> results/team/evo3.json"""
import json
import numpy as np
import v6
from probalign.genome import revcomp
from probalign.submodel import TS
from probalign import metric
from common import load, RES
import team_common as tc
from loop_common import parallel_run

seq, conf = load()
tr = tc.qset("train3")
fam = dict(name="est", scheme="marginal")
Ls, th, _ = tc.calibrate("v7c", tc.v7, fam)
hits = parallel_run(tc.v7(fam))(tr["queries"])
cpg = np.zeros(len(seq), bool)
cpg[:-1] |= (seq[:-1] == 1) & (seq[1:] == 2)
cpg[1:] |= (seq[1:] == 2) & (seq[:-1] == 1)
cnt = np.zeros((2, 3))
used = 0
for q, h in zip(tr["queries"], hits):
    m = len(q)
    if len(h) == 0 or h[0]["score"] < metric.threshold_for(m, Ls, th) + 10:
        continue
    h = h[0]
    if h["gend"] - h["gstart"] != m or h["qend"] - h["qstart"] != m:
        continue
    qq = q if h["strand"] == 1 else revcomp(q)
    g = seq[h["gstart"]:h["gend"]]
    ok = conf[h["gstart"]:h["gend"]] >= 0.99
    kind = np.where(qq == g, 0, np.where(qq == TS[g], 1, 2))
    np.add.at(cnt, (cpg[h["gstart"]:h["gend"]].astype(int)[ok], kind[ok]), 1)
    used += 1
(n0, ts0, tv0), (n1, ts1, tv1) = cnt
est = dict(queries_used=used, kappa=float(2 * ts0 / tv0), cpg_factor=float((ts1 / cnt[1].sum()) / (ts0 / cnt[0].sum())), counts=cnt.tolist())
print(est, "(simulator 3 truth: kappa=4, cpg=6)")
(RES / "team" / "evo3.json").write_text(json.dumps(est))
