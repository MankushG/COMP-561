"""Test reversed-genome decoy scores as an empirical null distribution."""
import numpy as np
from probalign import stats
from probalign.simulate import random_queries
from common import load, dev, get_pssm, get_stats, save

seq, conf = load()
cut = int(0.8 * len(seq))
n = 2 * len(seq)
S = get_pssm("marginal", 0.1)
D = np.ascontiguousarray(S[::-1])
st_u, _ = get_stats("marginal", 0.1, 8.0, 1.5)
rng = np.random.default_rng(31415)
LENS = (30, 50, 100, 200)
N = 200
seg = {m: [seq[s:s + m] for s in rng.integers(0, cut - m, N)] for m in LENS}
def blockshuf(x, b=10):
    k = len(x) // b
    blocks = [x[i * b:(i + 1) * b] for i in range(k)] + ([x[k * b:]] if len(x) % b else [])
    return np.concatenate([blocks[i] for i in rng.permutation(len(blocks))])
nulls = {"uniform": {m: random_queries(N, m, rng) for m in LENS},
         "shuffled-genomic": {m: [rng.permutation(x) for x in seg[m]] for m in LENS},
         "block-shuffled-genomic": {m: [blockshuf(x) for x in seg[m]] for m in LENS}}
d = dev()
real = {m: [d["queries"][i] for i in np.nonzero((d["length"] == m) & (d["mu"] == 0) & (d["indel"] == 0))[0][:N]] for m in LENS}
dec_real = stats.null_maxima(D, 8.0, 1.5, LENS, N, None, queries=real)
lam, K, beta = stats.fit_gumbel(dec_real, n)
st_d = stats.KAStats(lam, K, n, beta)
print(f"uniform-fitted: lambda={st_u.lam:.3f} K={st_u.K:.4f} beta={st_u.beta:.1f} | decoy-fitted on real dev queries: lambda={lam:.3f} K={K:.4f} beta={beta:.1f}")
out = {"decoy_fit": dict(lam=lam, K=K, beta=beta)}
ES = (0.01, 0.1, 1.0)
print("expected fraction with E<=e: " + ", ".join(f"{1 - np.exp(-e):.3f}" for e in ES))
for name, qsets in nulls.items():
    T = stats.null_maxima(S, 8.0, 1.5, LENS, N, None, queries=qsets)
    Dm = stats.null_maxima(D, 8.0, 1.5, LENS, N, None, queries=qsets)
    t = np.concatenate([T[m] for m in LENS])
    dd = np.concatenate([Dm[m] for m in LENS])
    ms = np.repeat(LENS, N)
    sym = float(((t > dd) + 0.5 * (t == dd)).mean())
    fu = [float((st_u.evalue(t, ms) <= e).mean()) for e in ES]
    fd = [float((st_d.evalue(t, ms) <= e).mean()) for e in ES]
    out[name] = dict(P_target_gt_decoy=sym, mean_target=float(t.mean()), mean_decoy=float(dd.mean()), frac_uniform_fit=fu, frac_decoy_fit=fd)
    print(f"{name:24s} P(target>decoy)={sym:.3f} mean T/D={t.mean():.2f}/{dd.mean():.2f} | uniform-fit: " + " ".join(f"{x:.3f}" for x in fu) + " | decoy-fit: " + " ".join(f"{x:.3f}" for x in fd), flush=True)
save("p4_decoy.json", out)
