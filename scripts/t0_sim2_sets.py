"""Query sets from the second simulator (Kimura kappa=4, CpG transition factor 6; same grid, dev region only).
train2 (parameter estimation), dev2 (working), devval2 (validation). Refuses to overwrite."""
import sys
import numpy as np
from probalign import genome, simulate, simulate2
from common import ROOT

KAPPA, CPG = 4.0, 6.0
seq, conf = genome.load_genome()
cut = int(0.8 * len(seq))
for name, seed, n in (("train2", 88001, 60), ("dev2", 88002, 60), ("devval2", 88003, 150)):
    path = ROOT / "devsets" / f"{name}.npz"
    if path.exists():
        sys.exit(f"{path} exists")
    rng = np.random.default_rng(seed)
    P = {k: [] for k in ("queries", "start", "end", "strand", "length", "mu", "indel")}
    for L in (30, 50, 100, 200):
        for mu in (0.0, 0.05, 0.10, 0.20):
            for ind in (0.0, 0.02):
                qs = simulate2.simulate_queries2(seq, conf, n, L, rng, region=(0, cut), mu=mu, kappa=KAPPA, cpg_factor=CPG, indel=ind)
                P["queries"] += qs["queries"]
                for k in ("start", "end", "strand"):
                    P[k].append(qs[k])
                P["length"].append(np.full(n, L))
                P["mu"].append(np.full(n, mu))
                P["indel"].append(np.full(n, ind))
    simulate.save_queryset(path, {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}, {"sim": 2, "kappa": KAPPA, "cpg": CPG, "seed": seed})
    print(name, len(P["queries"]))
