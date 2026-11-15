"""v4 = v3 with the substitution model estimated from the query population (t1_estimate.py). On the old simulator
the estimate is kappa=1.07, CpG x1.14 (i.e. ~Jukes-Cantor): confirm that v4 does not lose there."""
import json, numpy as np
from common import make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, compare
e = json.loads((RES / "t1_estimate_oldsim.json").read_text())
k, f = round(e["kappa"], 2), round(e["cpg_factor"], 2)
se = make_searcher(f"evo:kappa={k},cpg={f}", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
r = evaluate_method(f"v4 (old sim estimate: K2P kappa={k} + CpG x{f})", psearcher(se), ("dev", "devval"))
for s in ("dev", "devval"):
    compare(r[s], np.load(RES / "loop" / f"v3_glocal+margin__{s}.npz")["sens"], f"v4(est. on old sim) vs v3 [{s}]")
