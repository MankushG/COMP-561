"""Research phase P3b: is the reranker's gain just 'the whole query is homologous'? Test a model-based
version: query-global (glocal) rescoring of candidates, alone and maximised over mu_s."""
import numpy as np
from probalign import sw, evaluate as ev
from probalign.genome import revcomp
from common import load, dev, subset, get_pssm, get_stats, RES, save

seq, conf = load()
L = len(seq)
MUS = (0.05, 0.1, 0.2)
PS = {mu: get_pssm("marginal", mu) for mu in MUS}
ST = {mu: get_stats("marginal", mu, 8.0, 1.5)[0] for mu in MUS}
z = np.load(RES / "p0_candidates_test.npz")
R = z["rows"]
c = {k: R[:, i] for i, k in enumerate(z["cols"])}
qs = subset(dev(), z["idx"])
qi = c["qi"].astype(int)
nq = len(z["idx"])
G = np.zeros((len(R), 3))
for r in range(len(R)):
    q = qs["queries"][qi[r]]
    qq = q if c["strand"][r] == 1 else revcomp(q)
    m = len(q)
    pad = int(m - c["qlen"][r]) + 8
    a, b = max(0, int(c["gstart"][r]) - pad), min(L, int(c["gend"][r]) + pad)
    for t, mu in enumerate(MUS):
        G[r, t] = sw.glocal_window(PS[mu][a:b], qq, 8.0, 1.5)
m = z["m"][qi]
nle = np.stack([ST[mu].lam * G[:, t] - np.log(ST[mu].space(m)) for t, mu in enumerate(MUS)], 1)
nle_loc = np.stack([ST[mu].lam * c[v] - np.log(ST[mu].space(m)) for mu, v in zip(MUS, ("v05", "v10", "v20"))], 1)
def top1(score):
    per = np.zeros(nq)
    for q in np.unique(qi):
        w = np.nonzero(qi == q)[0]
        s = score[w]
        t = np.isclose(s, s.max(), atol=1e-9)
        per[q] = c["ok"][w][t].sum() / t.sum()
    return per
base = top1(c["v10"])
out = {}
print(f"local Viterbi mu_s=0.1: {base.mean():.4f}")
for name, s in (("glocal mu_s=0.05", G[:, 0]), ("glocal mu_s=0.1", G[:, 1]), ("glocal mu_s=0.2", G[:, 2]), ("glocal, max over mu_s of -ln E", nle.max(1)),
                ("local, max over mu_s of -ln E", nle_loc.max(1)), ("local + glocal (mu_s=0.1) sum", c["v10"] + G[:, 1])):
    per = top1(s)
    r = ev.mcnemar(per, base)
    out[name] = dict(top1=float(per.mean()), vs_local=r)
    print(f"  {name:36s} top1={per.mean():.4f}  vs local: {r[0]:3d}/{r[1]:3d} p={r[2]:.3g}")
np.savez_compressed(RES / "p3b_glocal.npz", G=G)
save("p3b_glocal.json", out)
