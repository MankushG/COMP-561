"""Evaluate the full search pipeline against exhaustive oracle and BLAST."""
import sys, time
import numpy as np
from probalign import evaluate as ev
from common import dev, dev_subset, subset, make_searcher, run_searcher, save_per, save, cell_table, fmt_table, SEEDINGS, RES
import json

mu_s = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
per_cell = int(sys.argv[2]) if len(sys.argv) > 2 else 60
only = sys.argv[3:]
idx = dev_subset(per_cell)
qs = subset(dev(), idx)
CONFIGS = [(f"{sd} / marginal", "marginal", sd) for sd in SEEDINGS]
CONFIGS += [(f"{sd} / ml", "ml", sd) for sd in ("ml-k11", "ml-k7", "fam-w9")] + [("fam-w9 / expected", "expected", "fam-w9")]
out = RES / "e4" / f"mu{mu_s:g}_n{per_cell}"
summ = json.loads((out / "summary.json").read_text()) if (out / "summary.json").exists() else {}
for name, scheme, sd in CONFIGS:
    if only and not any(o in name for o in only):
        continue
    se = make_searcher(scheme, mu_s, **SEEDINGS[sd])
    se.search(qs["queries"][0])
    hits, infos, spq = run_searcher(se, qs["queries"])
    s, per = ev.evaluate(hits, qs)
    post = np.array([se.stats.posterior(h["score"], len(q))[0] if len(h) else 0.0 for h, q in zip(hits, qs["queries"])])
    save_per(str(out.relative_to(RES) / (name.replace(" / ", "__") + ".npz")), per, idx=idx, top_posterior=post,
             seed_hits=np.array([i["seed_hits"] for i in infos]), gapped=np.array([i["gapped"] for i in infos]))
    s.update(ms_per_query=spq * 1e3, expansion=se.index.expansion,
             seed_hits=float(np.mean([i["seed_hits"] for i in infos])), gapped=float(np.mean([i["gapped"] for i in infos])))
    summ[name] = s
    top1 = np.array([p["top1"] for p in per])
    print(f"== {name}: top1={s['top1']:.4f} [{s['top1_ci'][0]:.3f},{s['top1_ci'][1]:.3f}] recall@1e-3={s['recall@0.001']:.4f} "
          f"recall@10={s['recall@10']:.4f} false/q@1e-3={s['false_per_query@0.001']:.3f} seed hits/q={s['seed_hits']:.0f} "
          f"gapped/q={s['gapped']:.1f} {s['ms_per_query']:.2f} ms/q")
    print(fmt_table(cell_table(top1, qs), "top1 by length x mu"), flush=True)
    save(str(out.relative_to(RES) / "summary.json"), summ)
