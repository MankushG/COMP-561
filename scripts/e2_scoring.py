"""Compare ml, expected, and marginal PSSM scoring with exhaustive search."""
import sys, time
import numpy as np
from probalign import evaluate as ev
from common import get_pssm, get_stats, dev, dev_subset, subset, run_exhaustive, save_per, save, cell_table, fmt_table

idx = dev_subset(60)
qs = subset(dev(), idx)
configs = [(s, mu, 8.0, 1.5) for s in ("ml", "expected", "marginal") for mu in (0.05, 0.1, 0.2)]
configs += [("marginal", 0.1, 5.0, 1.0), ("marginal", 0.1, 11.0, 2.0), ("marginal", 0.02, 8.0, 1.5)]
if len(sys.argv) > 1:
    configs = [c for c in configs if c[0] in sys.argv[1:]]
summ = {}
for scheme, mu_s, go, ge in configs:
    tag = f"{scheme}_mu{mu_s:g}_go{go:g}_ge{ge:g}"
    st, _ = get_stats(scheme, mu_s, go, ge)
    t = time.time()
    hits = run_exhaustive(get_pssm(scheme, mu_s), qs["queries"], st, go, ge)
    s, per = ev.evaluate(hits, qs)
    save_per(f"e2/{tag}.npz", per, idx=idx)
    s.update(lam=st.lam, K=st.K, sec=time.time() - t)
    summ[tag] = s
    top1 = np.array([p["top1"] for p in per])
    print(f"== {tag}: lambda={st.lam:.3f} K={st.K:.4f} top1={s['top1']:.4f} [{s['top1_ci'][0]:.3f},{s['top1_ci'][1]:.3f}] "
          f"recall@1e-3={s['recall@0.001']:.4f} false/q@1e-3={s['false_per_query@0.001']:.3f} ({s['sec']:.0f}s)")
    print(fmt_table(cell_table(top1, qs), "top1 by length x mu"), flush=True)
    save("e2/summary.json", summ)
