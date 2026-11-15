"""Tune ungapped extension and candidate count parameters on dev queries."""
import numpy as np
from probalign import evaluate as ev
from probalign.index import build_index
from common import load, dev, dev_subset, subset, make_searcher, run_searcher, save, SEEDINGS

seq, conf = load()
qs = subset(dev(), dev_subset(20, seed=7))
rows = []
for sd in ("fam-w9", "adapt-k7"):
    ix = build_index(seq, conf, **SEEDINGS[sd])
    for xdrop, tu, mg in ((12, 14, 100), (12, 17, 100), (12, 20, 100), (12, 23, 100), (8, 17, 100), (20, 17, 100),
                          (12, 17, 30), (12, 20, 30), (20, 20, 30)):
        se = make_searcher("marginal", 0.1, index=ix, xdrop=float(xdrop), t_ungapped=float(tu))
        se.max_gapped = mg
        se.search(qs["queries"][0])
        hits, infos, spq = run_searcher(se, qs["queries"])
        s, per = ev.evaluate(hits, qs)
        rows.append(dict(seeding=sd, xdrop=xdrop, t_ungapped=tu, max_gapped=mg, top1=s["top1"], recall10=s["recall@10"],
                         gapped=float(np.mean([i["gapped"] for i in infos])), ms=spq * 1e3))
        print(f"{sd:9s} xdrop={xdrop:2d} t_u={tu:2d} max_gapped={mg:3d}: top1={s['top1']:.4f} recall@10={s['recall@10']:.4f} "
              f"gapped/q={rows[-1]['gapped']:6.1f} {rows[-1]['ms']:6.2f} ms/q", flush=True)
save("e4a_tune.json", rows)
