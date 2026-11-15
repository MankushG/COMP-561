"""Evaluate v2, ablations, and baselines on heldout2/."""
import hashlib, sys, time, json
from pathlib import Path
import numpy as np
from probalign import evaluate as ev, blast, simulate
from common import (ROOT, RES, load, dev, dev_subset, subset, get_pssm, get_stats, make_searcher, run_searcher,
                    run_exhaustive, save_per, save, SEEDINGS)

dry = len(sys.argv) > 1 and sys.argv[1] == "--dry-run-dev"
if dry:
    qs = subset(dev(), dev_subset(int(sys.argv[2]), seed=3))
    out = "final2_dryrun"
else:
    lock = ROOT / "heldout2" / "FINAL_EVAL.lock"
    if lock.exists():
        sys.exit("FINAL_EVAL.lock exists: the held-out evaluation has already been run. Refusing.")
    path = ROOT / "heldout2" / "test.npz"
    h = hashlib.sha256(path.read_bytes()).hexdigest()
    assert h == (ROOT / "heldout2" / "SHA256SUMS").read_text().split()[0], "held-out set was modified"
    lock.write_text(f"started {time.ctime()} sha256 {h}\n")
    qs = simulate.load_queryset(path)
    out = "final2"
seq, conf = load()
GO, GE = 8.0, 1.5
PIPE = {"v2 pBLAST-map (adapt-k7 / marginal / glocal rerank)": ("marginal", 0.1, "adapt-k7", "glocal", 100.0),
        "v1 pBLAST-sensitive (adapt-k7 / marginal / local)": ("marginal", 0.1, "adapt-k7", None, 10.0),
        "v2 without marginal scores (ml / glocal)": ("ml", 0.1, "adapt-k7", "glocal", 100.0),
        "v2 without adaptive wildcard (ml-k7 / marginal / glocal)": ("marginal", 0.1, "ml-k7", "glocal", 100.0),
        "control: ml-k7 / ml scoring / local": ("ml", 0.1, "ml-k7", None, 10.0)}
ORACLE = {"oracle: exhaustive marginal local (mu_s=0.1)": ("marginal", 0.1)}
summ = {}
def record(name, hits, extra=None, **arrays):
    s, per = ev.evaluate(hits, qs)
    s.update(extra or {})
    summ[name] = s
    tag = name.split(" (")[0].replace(":", "").replace(" / ", "_").replace(" ", "_").replace("=", "")
    save_per(f"{out}/{tag}.npz", per, **arrays)
    save(f"{out}/summary.json", summ)
    print(f"{name:52s} top1={s['top1']:.4f} [{s['top1_ci'][0]:.4f},{s['top1_ci'][1]:.4f}] recall@1e-3={s['recall@0.001']:.4f} "
          f"recall@10={s['recall@10']:.4f} false/q@1e-3={s['false_per_query@0.001']:.3f}", flush=True)

db = blast.make_db(seq)
for task in blast.TASKS:
    record(f"BLAST {task}", blast.run_blast(db, qs["queries"], task=task))
for name, (scheme, mu_s, sd, rescore, ecut) in PIPE.items():
    se = make_searcher(scheme, mu_s, GO, GE, evalue=ecut, rescore=rescore, **SEEDINGS[sd])
    se.search(qs["queries"][0])
    hits, infos, spq = run_searcher(se, qs["queries"])
    post = np.array([se.stats.posterior(i["local_scores"], len(q))[0] if len(h) else 0.0 for h, q, i in zip(hits, qs["queries"], infos)])
    record(name, hits, {"ms_per_query": spq * 1e3, "seed_hits": float(np.mean([i["seed_hits"] for i in infos]))}, top_posterior=post)
for name, (scheme, mu_s) in ORACLE.items():
    st, _ = get_stats(scheme, mu_s, GO, GE)
    record(name, run_exhaustive(get_pssm(scheme, mu_s), qs["queries"], st, GO, GE))
if not dry:
    with open(lock, "a") as f:
        f.write(f"finished {time.ctime()}\n")
print("done")
