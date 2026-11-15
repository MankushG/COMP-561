"""Measure seed recall vs. random hits for ML and probabilistic seed indexes."""
import time, sys
import numpy as np
from probalign.index import build_index, seed_hits
from probalign.genome import revcomp
from probalign.simulate import random_queries
from common import load, dev, dev_subset, subset, save

seq, conf = load()
qs = subset(dev(), dev_subset(60))
rnd = random_queries(200, 100, np.random.default_rng(5))
PH = "111010010100110111"  # PatternHunter weight-11 spaced seed
configs = []  # (name, pattern, g, tau_abs, rho_rel, force_ml)
for k in (7, 8, 9, 10, 11, 12):
    configs.append((f"ml k={k}", k, 0, 0.0, 1.0, True))
for k in (10, 11, 12):
    for tau in (0.1, 0.05, 0.02, 0.005):
        configs.append((f"words k={k} tau={tau}", k, 0, tau, 0.0, True))
configs.append(("words-only k=11 tau=0.2 (no forced ML)", 11, 0, 0.2, 0.0, False))
for rho in (0.3, 0.1, 0.03):
    configs.append((f"words-rel k=11 rho={rho}", 11, 0, 0.0, rho, True))
configs.append(("ml spaced-w11", PH, 0, 0.0, 1.0, True))
configs.append(("words spaced-w11 tau=0.05", PH, 0, 0.05, 0.0, True))
for k in (10, 11, 12, 13):
    for g in (1, 2, 3):
        configs.append((f"adaptive k={k} g={g}", k, g, 0.0, 1.0, True))
for k, g in ((11, 2), (12, 2), (12, 3), (13, 3)):
    for tau in (0.1, 0.02):
        configs.append((f"adaptive+words k={k} g={g} tau={tau}", k, g, tau, 0.0, True))

rows = []
for name, pat, g, tau, rho, force in configs:
    t = time.time()
    ix = build_index(seq, conf, pat, g, tau, rho, force)
    bt = time.time() - t
    seeded = np.zeros(len(qs["queries"]), dtype=bool)
    for i, q in enumerate(qs["queries"]):
        qp = q if qs["strand"][i] == 1 else revcomp(q)
        h = seed_hits(qp, ix)
        if len(h):
            ts, te = qs["start"][i], qs["end"][i]
            seeded[i] = ((np.abs(h[:, 1] - h[:, 0] - ts) <= 15) & (h[:, 1] >= ts) & (h[:, 1] < te)).any()
    cost = np.mean([len(seed_hits(q, ix)) + len(seed_hits(revcomp(q), ix)) for q in rnd])
    row = {"name": name, "pattern": str(pat), "g": g, "tau": tau, "rho": rho, "force_ml": force, "expansion": ix.expansion,
           "entries": ix.n_entries, "build_s": bt, "recall": float(seeded.mean()), "random_hits_per_100mer": float(cost),
           "recall_by_len": {int(L): float(seeded[qs["length"] == L].mean()) for L in np.unique(qs["length"])},
           "recall_by_mu": {float(m): float(seeded[qs["mu"] == m].mean()) for m in np.unique(qs["mu"])},
           "recall_len30_mu0.2": float(seeded[(qs["length"] == 30) & (qs["mu"] == 0.2)].mean()),
           "seeded": seeded.astype(int).tolist()}
    rows.append(row)
    print(f"{name:40s} expansion={ix.expansion:6.2f} build={bt:5.1f}s recall={row['recall']:.4f} "
          f"(len30: {row['recall_by_len'][30]:.3f}, mu.2: {row['recall_by_mu'][0.2]:.3f}) random hits/100mer={cost:9.1f}", flush=True)
save("e3_seeding.json", rows)
