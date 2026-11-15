"""Estimate the substitution-model parameters from data, as one would with real queries:
align train2 queries with v3 (Jukes-Cantor scores), keep confident gap-free full-length top hits, and count
matches / transitions / transversions at high-confidence genome columns (c >= 0.99), split by CpG context."""
import json
import numpy as np
from probalign.genome import revcomp
from probalign.submodel import TS
from common import load, make_searcher, SEEDINGS, RES
from loop_common import qset, psearcher

import sys
from common import dev, dev_subset, subset
WHICH = sys.argv[1] if len(sys.argv) > 1 else "train2"
seq, conf = load()
tr = qset("train2") if WHICH == "train2" else subset(dev(), np.setdiff1d(dev_subset(100, seed=1), dev_subset(60)))
z = np.load(RES / "loop" / "v3_glocal+margin__null.npz")
Ls, th = z["Ls"], z["th"]
se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
hits = psearcher(se)(tr["queries"])
cpg = np.zeros(len(seq), bool)
cpg[:-1] |= (seq[:-1] == 1) & (seq[1:] == 2)
cpg[1:] |= (seq[1:] == 2) & (seq[:-1] == 1)
cnt = np.zeros((2, 3))
used = 0
for q, h in zip(tr["queries"], hits):
    m = len(q)
    if len(h) == 0 or h[0]["score"] < np.interp(np.log(m), np.log(Ls), th) + 10:
        continue
    h = h[0]
    if h["gend"] - h["gstart"] != m or h["qend"] - h["qstart"] != m:
        continue  # gap-free, full length
    qq = q if h["strand"] == 1 else revcomp(q)
    g = seq[h["gstart"]:h["gend"]]
    ok = conf[h["gstart"]:h["gend"]] >= 0.99
    ctx = cpg[h["gstart"]:h["gend"]].astype(int)
    kind = np.where(qq == g, 0, np.where(qq == TS[g], 1, 2))
    np.add.at(cnt, (ctx[ok], kind[ok]), 1)
    used += 1
(n0, ts0, tv0), (n1, ts1, tv1) = cnt
kappa = 2 * ts0 / tv0
tsr0 = ts0 / cnt[0].sum()
tsr1 = ts1 / cnt[1].sum()
est = dict(queries_used=used, kappa=float(kappa), cpg_factor=float(tsr1 / tsr0), mu_noncpg=float((ts0 + tv0) / cnt[0].sum()), counts=cnt.tolist())
print(est, "(truth: kappa=4, cpg=6 for train2; kappa=1, cpg=1 for the old simulator)")
(RES / ("t1_estimate.json" if WHICH == "train2" else "t1_estimate_oldsim.json")).write_text(json.dumps(est))
