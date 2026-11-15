"""Compare multi-mu glocal, uniqueness margin, and decoy-normalized scoring."""
import numpy as np
from probalign.index import build_index
from probalign.search import Searcher
from probalign.combine import MultiMuGlocal
from common import load, get_pssm, get_stats, make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, parallel_run, compare, breakdown

seq, conf = load()
base = np.load(RES / "loop" / "v2_glocal__dev.npz")["sens"]
v2 = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"])
v2.search(np.zeros(40, dtype=np.uint8))
# idea 2
scales = {}
for mu in (0.05, 0.1, 0.2):
    se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"])
    one = MultiMuGlocal(v2, {mu: (get_pssm("marginal", mu), np.array([30.0, 200.0]), np.zeros(2))})
    evaluate_method(f"i2 glocal mu{mu:g} on v2 candidates", parallel_run(one.search))
    z = np.load(RES / "loop" / f"i2_glocal_mu{mu:g}_on_v2_candidates__null.npz")
    scales[mu] = (get_pssm("marginal", mu), z["Ls"], z["th"])
mm = MultiMuGlocal(v2, scales)
r = evaluate_method("i2 multi-mu glocal", parallel_run(mm.search))
compare(r["dev"], base, "multi-mu vs v2")
print(breakdown(r["dev"]))
mm2 = MultiMuGlocal(v2, {k: scales[k] for k in (0.1, 0.2)})
r = evaluate_method("i2 multi-mu glocal (0.1, 0.2)", parallel_run(mm2.search))
compare(r["dev"], base, "multi-mu(.1,.2) vs v2")
# idea 3
def margin(w):
    def fn(q):
        h = v2.search(q)
        if len(h) == 0:
            return h
        h = h.copy()
        s = h["score"]
        second = s[1] if len(s) > 1 else s[0] - 15.0
        h["score"][0] = s[0] + w * min(s[0] - second, 15.0)
        return h
    return fn
for w in (0.25, 0.5, 1.0):
    r = evaluate_method(f"i3 margin w{w:g}", parallel_run(margin(w)))
    compare(r["dev"], base, f"margin w={w} vs v2")
# idea 4
st = get_stats("marginal", 0.1, 8.0, 1.5)[0]
dec = Searcher(np.ascontiguousarray(v2.S[::-1]), build_index(np.ascontiguousarray(seq[::-1]), np.ascontiguousarray(conf[::-1]), **SEEDINGS["adapt-k7"]),
               go=8.0, ge=1.5, xdrop=12.0, t_ungapped=20.0, max_gapped=30, min_score=lambda m: st.min_score(m, 100.0), stats=st, rescore="glocal")
dec.search(np.zeros(40, dtype=np.uint8))
def decoy(w):
    def fn(q):
        h = v2.search(q)
        if len(h) == 0:
            return h
        d = dec.search(q)
        h = h.copy()
        h["score"] -= w * (d["score"][0] if len(d) else h["score"].min() - 10.0)
        return h
    return fn
for w in (0.5, 1.0):
    r = evaluate_method(f"i4 decoy-normalised w{w:g}", parallel_run(decoy(w)))
    compare(r["dev"], base, f"decoy w={w} vs v2")
