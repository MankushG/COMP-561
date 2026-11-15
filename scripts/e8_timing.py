"""Benchmark single-thread query runtime and index build cost."""
import time
import numpy as np
from probalign import blast, sw
from probalign.index import build_index
from common import load, dev, get_pssm, make_searcher, run_searcher, save, SEEDINGS

seq, conf = load()
d = dev()
db = blast.make_db(seq)
rows = {"index": {}, "ms_per_query": {}}
ixs = {}
for sd, kw in SEEDINGS.items():
    build_index(seq[:5000], conf[:5000], **kw)
    t = time.perf_counter()
    ixs[sd] = build_index(seq, conf, **kw)
    bt = time.perf_counter() - t
    ix = ixs[sd]
    mb = (ix.ukeys.nbytes + ix.starts.nbytes + ix.pos.nbytes) / 1e6
    rows["index"][sd] = dict(build_s=bt, entries=ix.n_entries, shapes=len(ix.shapes), MB=mb)
    print(f"index {sd:13s} build {bt:5.2f}s entries {ix.n_entries:8d} shapes {len(ix.shapes):3d} size {mb:6.1f} MB", flush=True)
S = get_pssm("marginal", 0.1)
for L in (30, 50, 100, 200):
    w = np.nonzero((d["length"] == L) & (d["mu"] == 0.05) & (d["indel"] == 0))[0][:200]
    qs = [d["queries"][i] for i in w]
    r = {}
    for sd in ("ml-k11", "fam-w11", "fam-w9", "adapt-k7"):
        se = make_searcher("marginal", 0.1, index=ixs[sd])
        se.search(qs[0])
        r[sd + " / marginal"] = run_searcher(se, qs)[2] * 1e3
    t = time.perf_counter()
    blast.run_blast(db, qs, task="blastn-w7", threads=1)
    r["BLAST blastn-w7"] = (time.perf_counter() - t) / len(qs) * 1e3
    t = time.perf_counter()
    blast.run_blast(db, qs, task="blastn", threads=1)
    r["BLAST blastn (w11)"] = (time.perf_counter() - t) / len(qs) * 1e3
    t = time.perf_counter()
    for q in qs[:10]:
        sw.sw_scan(S, q, 8.0, 1.5)
        sw.sw_scan(S, q[::-1].copy(), 8.0, 1.5)
    r["exhaustive oracle"] = (time.perf_counter() - t) / 10 * 1e3
    rows["ms_per_query"][L] = r
    print(f"m={L:3d}: " + "  ".join(f"{k}={v:.2f}ms" for k, v in r.items()), flush=True)
save("e8_timing.json", rows)
