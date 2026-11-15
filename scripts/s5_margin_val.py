"""Validate idea 3 (margin statistic, w=0.5) on devval; then try richer uniqueness statistics (idea 5)."""
import numpy as np
from common import make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, parallel_run, compare, breakdown

v2 = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"])
v2.search(np.zeros(40, dtype=np.uint8))
B = {s: np.load(RES / "loop" / f"v2_glocal__{s}.npz")["sens"] for s in ("dev", "devval")}
def margin(w, cap=15.0):
    def fn(q):
        h = v2.search(q)
        if len(h) == 0:
            return h
        h = h.copy()
        s = h["score"]
        second = s[1] if len(s) > 1 else s[0] - cap
        h["score"][0] = s[0] + w * min(s[0] - second, cap)
        return h
    return fn
r = evaluate_method("i3 margin w0.5", parallel_run(margin(0.5)), ("dev", "devval"))
compare(r["devval"], B["devval"], "margin w=0.5 vs v2 [devval]")
# idea 5: (a) margin against the mean of ranks 2-4; (b) uncapped; (c) cap 8; (d) w=0.75
def meanmargin(w, k=3, cap=15.0):
    def fn(q):
        h = v2.search(q)
        if len(h) == 0:
            return h
        h = h.copy()
        s = h["score"]
        rest = s[1:1 + k]
        ref = rest.mean() if len(rest) else s[0] - cap
        h["score"][0] = s[0] + w * min(s[0] - ref, cap)
        return h
    return fn
M3 = r["dev"]
for name, fn in (("i5 margin vs mean of ranks 2-4, w0.5", meanmargin(0.5)), ("i5 margin w0.5 cap 8", margin(0.5, 8.0)),
                 ("i5 margin w0.5 cap 30", margin(0.5, 30.0)), ("i5 margin w0.75", margin(0.75))):
    x = evaluate_method(name, parallel_run(fn))
    compare(x["dev"], M3, "vs margin w0.5")
    compare(x["dev"], B["dev"], "vs v2")
