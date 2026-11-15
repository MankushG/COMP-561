"""Generate devval, null calibration, and heldout3 query sets."""
import hashlib, sys
import numpy as np
from probalign import genome, simulate
import make_querysets as mq

seq, conf = genome.load_genome()
cut = int(0.8 * len(seq))
ROOT = mq.ROOT
def gen(path, region, seed, n, meta):
    if path.exists():
        sys.exit(f"{path} exists")
    path.parent.mkdir(exist_ok=True)
    mq.N = n
    simulate.save_queryset(path, mq.make(seq, conf, region, seed), meta)
    return hashlib.sha256(path.read_bytes()).hexdigest()
print("devval", gen(ROOT / "devsets" / "devval.npz", (0, cut), 77001, 150, {"split": "devval"})[:12])
h = gen(ROOT / "heldout3" / "test.npz", (cut, len(seq)), 2026111503, 400, {"split": "heldout3"})
(ROOT / "heldout3" / "SHA256SUMS").write_text(f"{h}  test.npz\n")
(ROOT / "heldout3" / "README.md").write_text("Third held-out set. Do not read, inspect or evaluate before the final evaluation.\n")
rng = np.random.default_rng(77002)
qs = []
ln = []
for m in (30, 50, 100, 200):
    for s in rng.integers(0, cut - m, 1000):
        qs.append(rng.permutation(seq[s:s + m]))
        ln.append(m)
z = np.zeros(len(qs), dtype=np.int64)
simulate.save_queryset(ROOT / "devsets" / "null.npz", {"queries": qs, "start": z, "end": z, "strand": z.astype(np.int8), "length": np.array(ln)}, {"split": "null"})
print("heldout3", h[:12], "null", len(qs))
