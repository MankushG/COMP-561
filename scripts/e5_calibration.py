"""Check E-value calibration on random, shuffled, and reversed null queries."""
import sys
import numpy as np
from probalign import stats
from probalign.simulate import random_queries
from common import load, get_pssm, get_stats, save

scheme, mu_s, go, ge = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
seq, conf = load()
cut = int(0.8 * len(seq))
st, _ = get_stats(scheme, mu_s, go, ge)
S = get_pssm(scheme, mu_s)
rng = np.random.default_rng(999)
LENS = (30, 50, 100, 200)
N = 400
nulls = {"uniform": {m: random_queries(N, m, rng) for m in LENS}}
seg = {m: [seq[s:s + m] for s in rng.integers(0, cut - m, N)] for m in LENS}
nulls["shuffled-genomic"] = {m: [rng.permutation(x) for x in seg[m]] for m in LENS}
nulls["reversed-genomic"] = {m: [np.ascontiguousarray(x[::-1]) for x in seg[m]] for m in LENS}
out = {"lam": st.lam, "K": st.K, "beta": st.beta}
ES = (0.01, 0.1, 1.0, 10.0)
print(f"{scheme} mu_s={mu_s} gaps {go}/{ge}: lambda={st.lam:.3f} K={st.K:.4f} beta={st.beta:.1f}")
print("fraction of null queries whose best hit has E <= e; expected 1-exp(-e) = " + ", ".join(f"{1 - np.exp(-e):.3f}" for e in ES))
for name, qsets in nulls.items():
    mx = stats.null_maxima(S, go, ge, LENS, N, None, queries=qsets)
    out[name] = {}
    for m in LENS:
        E = st.evalue(mx[m], m)
        fr = [float((E <= e).mean()) for e in ES]
        out[name][m] = {"frac": fr, "maxima": mx[m].tolist()}
        print(f"  {name:17s} m={m:3d}: " + "  ".join(f"E<={e:g}: {f:.3f}" for e, f in zip(ES, fr)), flush=True)
save(f"e5_calibration_{scheme}_mu{mu_s:g}.json", out)
