"""Second held-out query set (see RESEARCH.md §6): same region and grid as heldout/, new seed.
Generated ONCE, before any research-phase prototype. Refuses to overwrite."""
import hashlib, sys
import numpy as np
from probalign import genome, simulate
from make_querysets import make, SPLIT, ROOT, N

path = ROOT / "heldout2" / "test.npz"
if path.exists():
    sys.exit("heldout2 exists; refusing to overwrite")
seq, conf = genome.load_genome()
cut = int(SPLIT * len(seq))
path.parent.mkdir(exist_ok=True)
qs = make(seq, conf, (cut, len(seq)), 2026111502)
simulate.save_queryset(path, qs, {"split": "heldout2", "region": (cut, len(seq)), "seed": 2026111502, "N": N})
h = hashlib.sha256(path.read_bytes()).hexdigest()
(path.parent / "SHA256SUMS").write_text(f"{h}  {path.name}\n")
(path.parent / "README.md").write_text("Second held-out set. Do not edit, regenerate, inspect, or evaluate on it.\nOnly scripts/final_eval2.py may read it, once (writes FINAL_EVAL.lock).\n")
print(len(qs["queries"]), h[:16])
