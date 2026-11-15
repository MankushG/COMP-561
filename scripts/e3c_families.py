"""Evaluate adaptive spaced-seed shape families."""
import time
import numpy as np
from probalign.index import build_index
from probalign.simulate import random_queries
from common import load, dev, dev_subset, subset, save, seed_eval, random_shapes

seq, conf = load()
qs = subset(dev(), dev_subset(60))
rnd = random_queries(200, 100, np.random.default_rng(5))
PH = "111010010100110111"
configs = []
for k in (7, 8, 9):
    for g in (1, 2):
        configs.append((f"adaptive k={k} g={g}", dict(pattern=k, g=g)))
configs.append(("adaptive+words k=9 g=2 tau=0.02", dict(pattern=9, g=2, tau_abs=0.02, rho_rel=0.0)))
for w in (11, 12, 9):
    rs = random_shapes(w, w + 7, 16, seed=w)
    for F in (1, 2, 4, 8, 16):
        fam = ([PH] + rs)[:F] if w == 11 else rs[:F]
        configs.append((f"spaced-family w={w} F={F}", dict(family=fam)))
        if F in (4, 16):
            configs.append((f"spaced-family w={w} F={F} gain=1.0", dict(family=fam, wild_gain=1.0)))
    configs.append((f"spaced-family w={w} F=8 + words tau=0.02", dict(family=(([PH] + rs) if w == 11 else rs)[:8], tau_abs=0.02, rho_rel=0.0)))
rows = []
for name, kw in configs:
    t = time.time()
    ix = build_index(seq, conf, **kw)
    bt = time.time() - t
    seeded, cost = seed_eval(ix, qs, rnd)
    rows.append({"name": name, "kw": {k: (v if not isinstance(v, list) else list(v)) for k, v in kw.items()}, "expansion": ix.expansion,
                 "recall": float(seeded.mean()), "random_hits_per_100mer": cost, "build_s": bt,
                 "recall_len30": float(seeded[qs["length"] == 30].mean()), "recall_mu0.2": float(seeded[qs["mu"] == 0.2].mean()),
                 "seeded": seeded.astype(int).tolist()})
    print(f"{name:42s} expansion={ix.expansion:5.2f} recall={seeded.mean():.4f} (len30: {rows[-1]['recall_len30']:.3f}, "
          f"mu.2: {rows[-1]['recall_mu0.2']:.3f}) random hits/100mer={cost:8.1f}", flush=True)
    save("e3c_families.json", rows)
