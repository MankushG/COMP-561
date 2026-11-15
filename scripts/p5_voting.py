"""soft diagonal voting. Candidate recall = true diagonal band among the top N
bands, vs. the current pipeline (adapt-k7 seeds + ungapped X-drop + <= 30 gapped alignments: candidate recall 0.950)."""
import time
import numpy as np
from probalign.genome import revcomp
from probalign.index import build_index
from probalign.vote import Voter, BAND
from common import load, dev, dev_subset, subset, get_pssm, save

seq, conf = load()
S = get_pssm("marginal", 0.1)
qs = subset(dev(), dev_subset(60))
NS = (1, 3, 10, 30)
rows = []
for k in (5, 6, 7, 8):
    ix = build_index(seq, conf, pattern=k)
    for mode, mname in ((0, "hit count"), (1, "PSSM log-odds"), (2, "PSSM log-odds + IDF")):
        vt = Voter(S, ix, mode)
        vt.top_bands(qs["queries"][0], 3)
        rank = np.full(len(qs["queries"]), 10 ** 6)
        t = time.perf_counter()
        for i, q in enumerate(qs["queries"]):
            best = {}
            for strand, qq in ((1, q), (-1, revcomp(q))):
                d, v = vt.top_bands(qq, max(NS))
                for dd, vv in zip(d, v):
                    best[(strand, int(dd))] = float(vv)
            order = sorted(best, key=lambda x: -best[x])
            for r, (strand, dd) in enumerate(order[:max(NS)]):
                if strand == qs["strand"][i] and abs(dd - qs["start"][i]) <= BAND + 8:
                    rank[i] = r
                    break
        dt = (time.perf_counter() - t) / len(rank) * 1e3
        rec = {n: float((rank < n).mean()) for n in NS}
        short = (qs["length"] == 30) & (qs["mu"] == 0.2)
        rows.append(dict(k=k, mode=mname, recall=rec, recall30_len30_mu02=float((rank[short] < 30).mean()), ms=dt))
        print(f"k={k} {mname:22s} band recall@N: " + "  ".join(f"N={n}: {rec[n]:.4f}" for n in NS) + f"   (30bp, mu=.2 @30: {rows[-1]['recall30_len30_mu02']:.3f})  {dt:.2f} ms/q", flush=True)
save("p5_voting.json", rows)
