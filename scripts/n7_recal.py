"""confidence re-calibration. If the stated confidences are mis-calibrated (here: true P(correct) = c^2),
learn a monotone map c -> actual accuracy from confidently aligned queries and score with the corrected values.
Sets from the FROZEN simulator with conf_gamma=2 (dev region): train_g2 / dev_g2 / devval_g2."""
import sys, numpy as np
from probalign import simulate, model
from probalign.genome import revcomp
from common import load, make_searcher, SEEDINGS, RES, ROOT, dev, dev_subset, subset
from loop_common import evaluate_method, psearcher, compare, qset
import make_querysets as mq

seq, conf = load()
cut = int(0.8 * len(seq))
for name, seed, n in (("train_g2", 99001, 60), ("dev_g2", 99002, 60), ("devval_g2", 99003, 150)):
    path = ROOT / "devsets" / f"{name}.npz"
    if not path.exists():
        rng = np.random.default_rng(seed)
        P = {k: [] for k in ("queries", "start", "end", "strand", "length", "mu", "indel")}
        for L in mq.LENGTHS:
            for mu in mq.MUS:
                for ind in mq.INDELS:
                    qs = simulate.simulate_queries(seq, conf, n, L, rng, region=(0, cut), mu=mu, indel=ind, conf_gamma=2.0)
                    P["queries"] += qs["queries"]
                    for k in ("start", "end", "strand"):
                        P[k].append(qs[k])
                    P["length"].append(np.full(n, L))
                    P["mu"].append(np.full(n, mu))
                    P["indel"].append(np.full(n, ind))
        simulate.save_queryset(path, {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}, {"conf_gamma": 2.0, "seed": seed})
z = np.load(RES / "loop" / "v3_glocal+margin__null.npz")
Ls, th = z["Ls"], z["th"]
se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
run = psearcher(se)

def recalibrate(train, tag):
    hits = run(train["queries"])
    cbin = np.round(conf * 100).astype(int)
    n = np.zeros(101)
    k = np.zeros(101)
    for q, h in zip(train["queries"], hits):
        m = len(q)
        if len(h) == 0 or h[0]["score"] < np.interp(np.log(m), np.log(Ls), th) + 5:
            continue
        h = h[0]
        if h["gend"] - h["gstart"] != m or h["qend"] - h["qstart"] != m:
            continue
        qq = q if h["strand"] == 1 else revcomp(q)
        sl = slice(h["gstart"], h["gend"])
        np.add.at(n, cbin[sl], 1)
        np.add.at(k, cbin[sl], (qq == seq[sl]).astype(float))
    mu_bar = 1 - (k[100] / n[100]) / model.C_MAX  # conf "1.00" columns: assume they really are ~0.9975
    use = np.nonzero(n > 0)[0]
    a = ((k[use] / n[use]) - mu_bar / 3) / (1 - 4 * mu_bar / 3)
    vals = list(a)
    wts = list(n[use])
    blocks = [[i] for i in range(len(use))]  # weighted pool-adjacent-violators
    i = 0
    while i < len(vals) - 1:
        if vals[i] > vals[i + 1]:
            w = wts[i] + wts[i + 1]
            v = (vals[i] * wts[i] + vals[i + 1] * wts[i + 1]) / w
            vals[i:i + 2] = [v]
            wts[i:i + 2] = [w]
            blocks[i:i + 2] = [blocks[i] + blocks[i + 1]]
            i = max(i - 1, 0)
        else:
            i += 1
    fit = np.zeros(len(use))
    for v, b in zip(vals, blocks):
        fit[b] = v
    cmap = np.interp(np.arange(101), use, np.clip(fit, 0.25, 1.0))
    np.save(RES / f"recal_{tag}.npy", cmap[cbin])
    print(f"[{tag}] mu_bar={mu_bar:.3f}; stated conf -> estimated accuracy: " + ", ".join(f"{c / 100:.2f}->{cmap[c]:.2f}" for c in (40, 50, 60, 70, 80, 90, 95, 99, 100)), flush=True)

recalibrate(qset("train_g2"), "g2")
recalibrate(subset(dev(), np.setdiff1d(dev_subset(100, seed=1), dev_subset(60))), "old")
rg = make_searcher("recal:g2", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
ro = make_searcher("recal:old", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
A = evaluate_method("v3 glocal+margin", run, ("dev_g2", "devval_g2", "dev", "devval"))
B = evaluate_method("v3 + recalibrated conf (g2)", psearcher(rg), ("dev_g2", "devval_g2"))
C = evaluate_method("v3 + recalibrated conf (old)", psearcher(ro), ("dev", "devval"))
for s in ("dev_g2", "devval_g2"):
    compare(B[s], A[s], f"recalibrated vs stated conf [{s}] (true P = c^2)")
for s in ("dev", "devval"):
    compare(C[s], A[s], f"recalibrated vs stated conf [{s}] (calibrated data)")
