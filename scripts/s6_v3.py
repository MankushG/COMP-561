"""v3 = v2 + margin (integrated in Searcher): confirm it reproduces the prototype, then error analysis."""
import numpy as np
from common import make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, compare
from s2_errors import analyse
se = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
run = psearcher(se)
r = evaluate_method("v3 glocal+margin", run, ("dev", "devval"))
proto = np.load(RES / "loop" / "i3_margin_w0.5__dev.npz")["sens"]
print("identical to prototype:", bool((proto == r["dev"]).all()))
analyse("v3 glocal+margin", run)
