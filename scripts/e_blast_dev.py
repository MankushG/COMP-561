"""Baseline B1: NCBI blastn (4 parameterisations) on the ML sequence, full dev set."""
import time, sys
import numpy as np
from probalign import blast, evaluate as ev
from common import load, dev, save_per, cell_table, fmt_table, save

seq, conf = load()
d = dev()
db = blast.make_db(seq)
summ = {}
for task in blast.TASKS:
    t = time.time()
    hits = blast.run_blast(db, d["queries"], task=task, threads=4)
    dt = (time.time() - t) / len(d["queries"])
    s, per = ev.evaluate(hits, d)
    save_per(f"dev/blast_{task}.npz", per)
    s["sec_per_query"] = dt
    summ[task] = s
    top1 = np.array([p["top1"] for p in per])
    print(f"== {task}: top1={s['top1']:.4f} recall@1e-3={s['recall@0.001']:.4f} recall@10={s['recall@10']:.4f} "
          f"false/q@1e-3={s['false_per_query@0.001']:.3f} {dt*1e3:.2f} ms/query")
    print(fmt_table(cell_table(top1, d), "top1 by length (rows) x mu (cols)"), flush=True)
save("dev/blast_summary.json", summ)
