"""Generate the dev and held-out query sets ONCE. Refuses to overwrite.
Grid: length x mu x indel, N queries per cell. Dev origins in [0, 0.8L); held-out in [0.8L, L)."""
import hashlib, sys
from pathlib import Path
import numpy as np
from probalign import genome, simulate

ROOT = Path(__file__).resolve().parent.parent
LENGTHS, MUS, INDELS, N = (30, 50, 100, 200), (0.0, 0.05, 0.10, 0.20), (0.0, 0.02), 400
SPLIT = 0.8


def make(seq, conf, region, seed):
    rng = np.random.default_rng(seed)
    parts = {"queries": [], "start": [], "end": [], "strand": [], "length": [], "mu": [], "indel": []}
    for L in LENGTHS:
        for mu in MUS:
            for ind in INDELS:
                qs = simulate.simulate_queries(seq, conf, N, L, rng, region=region, mu=mu, indel=ind)
                parts["queries"] += qs["queries"]
                for k in ("start", "end", "strand"):
                    parts[k].append(qs[k])
                parts["length"].append(np.full(N, L))
                parts["mu"].append(np.full(N, mu))
                parts["indel"].append(np.full(N, ind))
    return {k: (v if k == "queries" else np.concatenate(v)) for k, v in parts.items()}


if __name__ == "__main__":
    seq, conf = genome.load_genome()
    cut = int(SPLIT * len(seq))
    for name, path, region, seed in (("dev", ROOT / "devsets" / "dev.npz", (0, cut), 1),
                                     ("heldout", ROOT / "heldout" / "test.npz", (cut, len(seq)), 20261114)):
        if path.exists():
            sys.exit(f"{path} exists; refusing to overwrite")
        path.parent.mkdir(exist_ok=True)
        qs = make(seq, conf, region, seed)
        simulate.save_queryset(path, qs, {"split": name, "region": region, "seed": seed, "N": N})
        h = hashlib.sha256(path.read_bytes()).hexdigest()
        (path.parent / "SHA256SUMS").write_text(f"{h}  {path.name}\n")
        print(name, len(qs["queries"]), "queries", h[:16])
