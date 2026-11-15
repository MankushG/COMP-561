"""Idea 8: decoy as an extra competitor in the margin: runner-up := max(target runner-up, best decoy glocal score).
Also 8b: posterior-odds statistic  g1 - log2(sum_{k>=2} 2^{g_k} + 2^{decoy}) (uses all competitors)."""
import numpy as np
from probalign.index import build_index
from probalign.search import Searcher
from common import load, get_stats, make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown

seq, conf = load()
st = get_stats("marginal", 0.1, 8.0, 1.5)[0]
v2 = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"])
v2.search(np.zeros(40, dtype=np.uint8))
dec = Searcher(np.ascontiguousarray(v2.S[::-1]), build_index(np.ascontiguousarray(seq[::-1]), np.ascontiguousarray(conf[::-1]), **SEEDINGS["adapt-k7"]),
               go=8.0, ge=1.5, xdrop=12.0, t_ungapped=20.0, max_gapped=30, min_score=lambda m: st.min_score(m, 100.0), stats=st, rescore="glocal")
dec.search(np.zeros(40, dtype=np.uint8))
base = np.load(RES / "loop" / "v3_glocal+margin__dev.npz")["sens"]
def a(w, cap=15.0):
    def fn(q):
        h = v2.search(q)
        if len(h) == 0:
            return h
        d = dec.search(q)
        h = h.copy()
        s = h["score"]
        ru = max(s[1] if len(s) > 1 else -1e9, d["score"][0] if len(d) else -1e9, s[0] - cap)
        h["score"][0] = s[0] + w * (s[0] - ru)
        return h
    return fn
def b(w, cap=15.0):
    def fn(q):
        h = v2.search(q)
        if len(h) == 0:
            return h
        d = dec.search(q)
        h = h.copy()
        s = h["score"]
        comp = np.concatenate([s[1:], d["score"][:1], [s[0] - cap]])
        lse = np.log2(np.sum(2.0 ** (comp - comp.max()))) + comp.max()
        h["score"][0] = s[0] + w * min(s[0] - lse, cap)
        return h
    return fn
for name, fn in (("i8 margin with decoy competitor w0.5", a(0.5)), ("i8 margin with decoy competitor w1", a(1.0)), ("i8b posterior-odds margin w0.5", b(0.5))):
    r = evaluate_method(name, parallel_run(fn))
    compare(r["dev"], base, "vs v3")
    print("  ", breakdown(r["dev"])["30bp"], breakdown(r["dev"])["50bp"])
