"""Evaluate the full search pipeline against exhaustive oracle and BLAST."""
import sys, time
import numpy as np
from probalign import evaluate as ev
from common import dev, dev_subset, subset, make_searcher, run_searcher, save_per, save, cell_table, fmt_table

mu_s = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
per_cell = int(sys.argv[2]) if len(sys.argv) > 2 else 60
idx = dev_subset(per_cell)
qs = subset(dev(), idx)
CONFIGS = {  # name: (scheme, index kwargs)
    "ml-seed11 + ml-score": ("ml", dict(pattern=11)),
    "ml-seed11 + marginal": ("marginal", dict(pattern=11)),
    "ml-seed9 + marginal": ("marginal", dict(pattern=9)),
    "ml-seed8 + marginal": ("marginal", dict(pattern=8)),
    "ml-seed7 + marginal": ("marginal", dict(pattern=7)),
    "words k11 tau.02 + marginal": ("marginal", dict(pattern=11, tau_abs=0.02, rho_rel=0.0)),
    "adaptive k11 g2 + marginal": ("marginal", dict(pattern=11, g=2)),
    "adaptive k11 g2 + ml-score": ("ml", dict(pattern=11, g=2)),
    "adaptive k10 g2 + marginal": ("marginal", dict(pattern=10, g=2)),
    "adaptive k10 g3 + marginal": ("marginal", dict(pattern=10, g=3)),
    "adaptive k9 g2 + marginal": ("marginal", dict(pattern=9, g=2)),
    "adaptive+words k11 g2 tau.02 + marginal": ("marginal", dict(pattern=11, g=2, tau_abs=0.02, rho_rel=0.0)),
}
summ = {}
for name, (scheme, kw) in CONFIGS.items():
    se = make_searcher(scheme, mu_s, **kw)
    se.search(qs["queries"][0])
    hits, infos, spq = run_searcher(se, qs["queries"])
    s, per = ev.evaluate(hits, qs)
    tag = name.replace(" ", "_").replace("+", "and")
    save_per(f"e4/mu{mu_s:g}/{tag}.npz", per, idx=idx)
    s.update(ms_per_query=spq * 1e3, expansion=se.index.expansion,
             seed_hits=float(np.mean([i["seed_hits"] for i in infos])), gapped=float(np.mean([i["gapped"] for i in infos])))
    summ[name] = s
    top1 = np.array([p["top1"] for p in per])
    print(f"== {name}: top1={s['top1']:.4f} [{s['top1_ci'][0]:.3f},{s['top1_ci'][1]:.3f}] recall@1e-3={s['recall@0.001']:.4f} "
          f"recall@10={s['recall@10']:.4f} false/q@1e-3={s['false_per_query@0.001']:.3f} seed hits/q={s['seed_hits']:.0f} "
          f"gapped/q={s['gapped']:.1f} {s['ms_per_query']:.2f} ms/q")
    print(fmt_table(cell_table(top1, qs), "top1 by length x mu"), flush=True)
    save(f"e4/mu{mu_s:g}/summary.json", summ)
