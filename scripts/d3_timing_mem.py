"""Diagnostic D3: Clean single-thread runtime and index-size benchmark (run only when machine is idle):
v9 (standard banded), v9 (Markov burst alpha=0.67), v7-fast, and NCBI blastn -word_size 7."""
import json, time
import numpy as np
import team_common as tc, final_method as fm
from probalign import blast, index
from common import load, RES

seq, conf = load()
out = {"index": {}, "ms_per_query": {}}

# Index build time & memory
for label, kw in (("k=7, g=1 (long)", dict(pattern=7, g=1)), ("k=6, g=1 (short)", dict(pattern=6, g=1))):
    t0 = time.perf_counter()
    ix = index.build_index(seq, conf, **kw)
    dt = time.perf_counter() - t0
    mb = (ix.ukeys.nbytes + ix.starts.nbytes + ix.pos.nbytes) / 1e6
    out["index"][label] = dict(build_s=round(dt, 3), size_mb=round(mb, 2), entries=int(ix.n_entries))
    print(f"Index {label:18s}: build={dt:.3f}s, size={mb:.2f} MB, entries={ix.n_entries}", flush=True)

qs_orig = tc.qset("dev")
qs_sim3 = tc.qset("dev3")
qs_chim = tc.qset("devchim")
# Build length-stratified benchmark samples (200 queries per length)
SAMPLES = {}
for L in (30, 50, 100, 200):
    idx = np.nonzero(qs_orig["length"] == L)[0][:200]
    SAMPLES[L] = [qs_orig["queries"][i] for i in idx]
for L in (70, 140):
    idx = np.nonzero(qs_chim["length"] == L)[0][:200]
    SAMPLES[L] = [qs_chim["queries"][i] for i in idx]

f_orig, f_sim3 = tc.families()["orig"], tc.families()["sim3"]
runners = {
    "v9": tc.v9(f_orig),
    "v9 (Markov burst, sim3)": tc.v9(f_sim3),
    "v7": tc.v7(f_orig),
}
for name, fn in runners.items():
    # Warmup
    for L in (30, 50, 100, 200):
        for q in SAMPLES[L][:5]:
            fn(q)
    row = {}
    for L in (30, 50, 70, 100, 140, 200):
        t0 = time.perf_counter()
        for q in SAMPLES[L]:
            fn(q)
        row[str(L)] = round((time.perf_counter() - t0) / len(SAMPLES[L]) * 1e3, 2)
    out["ms_per_query"][name] = row
    print(f"{name:26s}: " + "  ".join(f"{L}bp={row[str(L)]:.2f}ms" for L in (30, 50, 70, 100, 140, 200)), flush=True)

# Single-thread NCBI blastn -word_size 7
db = blast.make_db(seq)
blast.run_blast(db, SAMPLES[30][:10], task="blastn-w7", evalue=1000.0, threads=1)
row_b = {}
for L in (30, 50, 70, 100, 140, 200):
    t0 = time.perf_counter()
    blast.run_blast(db, SAMPLES[L], task="blastn-w7", evalue=1000.0, threads=1)
    row_b[str(L)] = round((time.perf_counter() - t0) / len(SAMPLES[L]) * 1e3, 2)
out["ms_per_query"]["BLAST-w7 (1 thread)"] = row_b
print(f"{'BLAST-w7 (1 thread)':26s}: " + "  ".join(f"{L}bp={row_b[str(L)]:.2f}ms" for L in (30, 50, 70, 100, 140, 200)), flush=True)

(RES / "team" / "diag").mkdir(parents=True, exist_ok=True)
(RES / "team" / "diag" / "d3_timing_mem.json").write_text(json.dumps(out, indent=1))
print("done")
