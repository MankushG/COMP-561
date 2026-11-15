"""Monte-Carlo likelihood-ratio upper bounds at 1% FPR for indel-free queries."""
import numpy as np
from probalign import simulate, sw, model
from probalign.genome import revcomp
from common import load, RES, save
from loop_common import qset

seq, conf = load()
cut = int(0.8 * len(seq))
rng = np.random.default_rng(4711)
NT, NN, NG = 3000, 3000, 300
out = {}
for mu in (0.0, 0.05, 0.1, 0.2):
    S = model.pssm_marginal(seq, conf, mu)  # exact LLR columns for this mu (conf clamped at C_MAX, mu floored)
    for L in (30, 50, 100, 200):
        qs = simulate.simulate_queries(seq, conf, NT, L, rng, region=(0, cut), mu=mu)
        llr = np.array([S[np.arange(s, s + L), (q if sd == 1 else revcomp(q))].sum() for q, s, sd in zip(qs["queries"], qs["start"], qs["strand"])])
        nulls = [rng.permutation(seq[s:s + L]) for s in rng.integers(0, cut - L, NN)]
        loc = rng.integers(0, len(seq) - L, NN)
        n1 = np.array([S[np.arange(s, s + L), q].sum() for q, s in zip(nulls, loc)])
        t1 = np.quantile(n1, 0.99, method="higher")
        pa = float((llr > t1).mean())
        both = []
        for q in nulls[:NG]:
            both += [np.ascontiguousarray(q), revcomp(q)]
        off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
        res = sw.glocal_scan_top2(S, np.concatenate(both), off, 1000.0, 1000.0)  # gaps forbidden -> ungapped LLR at every offset
        gmax = res[:, 0].reshape(-1, 2).max(1)
        t2 = np.quantile(gmax, 0.99, method="higher")
        pb = float((llr > t2).mean())
        out[f"{L},{mu}"] = dict(single_locus=pa, genome_wide=pb, thr_single=float(t1), thr_genome=float(t2), mean_llr=float(llr.mean()))
        print(f"L={L:3d} mu={mu:<4}: mean LLR {llr.mean():6.1f} bits | (a) single-locus power {pa:.3f} (thr {t1:5.1f}) | (b) genome-wide bound {pb:.3f} (thr {t2:5.1f})", flush=True)
save("u1_bound.json", out)
# compare methods on devval, indel-free queries
d = qset("devval")
w0 = d["indel"] == 0
M = {"BLAST-w7": "BLAST-w7", "v1 local": "v1_local", "v3": "v3_glocal+margin"}
print("\nsensitivity at 1% FPR on devval (indel-free, 150 queries per cell) vs the genome-wide bound (b):")
print("cell          bound(b)  " + "  ".join(f"{k:>9s}" for k in M))
for L in (30, 50, 100, 200):
    for mu in (0.0, 0.05, 0.1, 0.2):
        w = w0 & (d["length"] == L) & (d["mu"] == mu)
        vals = [np.load(RES / "loop" / f"{v}__devval.npz")["sens"][w].mean() for v in M.values()]
        print(f"L={L:3d} mu={mu:<4}   {out[f'{L},{mu}']['genome_wide']:.3f}     " + "  ".join(f"{x:9.3f}" for x in vals))
