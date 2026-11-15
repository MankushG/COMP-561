"""v7-fast: v7 + pruning of candidates whose ungapped score is < 0.3 x the best gapped score so far, + compiled
de-duplication. Must give the same accuracy as v7 on all four sets."""
import json, numpy as np
import v6
from common import RES
from loop_common import evaluate_method, parallel_run, compare
est = json.loads((RES / "t1_estimate.json").read_text())
EVO = f"evo:kappa={round(est['kappa'], 2)},cpg={round(est['cpg_factor'], 2)}"
for tag, scheme, sets in (("old sim", "marginal", ("dev", "devval")), ("realistic sim", EVO, ("dev2", "devval2"))):
    a = evaluate_method(f"v7-fast [{tag}]", parallel_run(v6.build(scheme, margin=0.0, prune=0.3).search), sets)
    for s in sets:
        compare(a[s], np.load(RES / "loop" / f"abl6_[{tag.replace(' ', '_')}]_-_uniqueness_margin__{s}.npz")["sens"], f"v7-fast vs v7 [{s}]")
