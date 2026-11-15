"""Extract candidate-hit feature tables on dev query subsamples."""
import numpy as np
from probalign import sw, evaluate as ev
from probalign.genome import revcomp
from probalign.index import build_index
from probalign.search import Searcher
from common import load, dev, dev_subset, subset, get_pssm, get_stats, make_searcher, SEEDINGS, RES

seq, conf = load()
L = len(seq)
MUS = (0.05, 0.1, 0.2)
GO, GE = 8.0, 1.5
PS = {mu: get_pssm("marginal", mu) for mu in MUS}
ST = {mu: get_stats("marginal", mu, GO, GE)[0] for mu in MUS}
se = make_searcher("marginal", 0.1, GO, GE, evalue=100.0, **SEEDINGS["adapt-k7"])
rseq, rconf = np.ascontiguousarray(seq[::-1]), np.ascontiguousarray(conf[::-1])
dec = Searcher(np.ascontiguousarray(PS[0.1][::-1]), build_index(rseq, rconf, **SEEDINGS["adapt-k7"]), go=GO, ge=GE,
               xdrop=12.0, t_ungapped=20.0, max_gapped=30, min_score=lambda m: ST[0.1].min_score(m, 100.0), stats=ST[0.1])
test_idx = dev_subset(60, seed=0)
train_idx = np.setdiff1d(dev_subset(60, seed=1), test_idx)
for name, idx in (("train", train_idx), ("test", test_idx)):
    qs = subset(dev(), idx)
    rows = []
    perq = []
    for qi, q in enumerate(qs["queries"]):
        hits = se.search(q)[:10]
        m = len(q)
        dh = dec.search(q)
        perq.append((m, len(hits), dh["score"][0] if len(dh) else 0.0))
        for h in hits:
            qq = q if h["strand"] == 1 else revcomp(q)
            a, b = max(0, h["gstart"] - 8), min(L, h["gend"] + 8)
            v = {mu: (h["score"] if mu == 0.1 else sw.sw_align(PS[mu][a:b], qq, GO, GE)[0]) for mu in MUS}
            f = {mu: sw.forward_window(PS[mu][a:b], qq, GO, GE) for mu in MUS}
            c = conf[h["gstart"]:h["gend"]]
            ok = ev.is_correct(h["gstart"], h["gend"], h["strand"], qs["start"][qi], qs["end"][qi], qs["strand"][qi])
            rows.append((qi, h["gstart"], h["gend"], h["strand"], v[0.05], v[0.1], v[0.2], f[0.05], f[0.1], f[0.2],
                         c.mean(), (c < 0.8).mean(), h["gend"] - h["gstart"], h["qend"] - h["qstart"], float(ok)))
        if qi % 400 == 0:
            print(name, qi, flush=True)
    rows = np.array(rows, dtype=np.float64)
    perq = np.array(perq)
    np.savez_compressed(RES / f"p0_candidates_{name}.npz", rows=rows, idx=idx, m=perq[:, 0], n_hits=perq[:, 1], decoy_best=perq[:, 2],
                        cols=np.array(["qi", "gstart", "gend", "strand", "v05", "v10", "v20", "f05", "f10", "f20", "mconf", "lowfrac", "glen", "qlen", "ok"]))
    print(name, "queries", len(idx), "candidates", len(rows), "queries with a correct candidate", len(np.unique(rows[rows[:, -1] > 0, 0])))
