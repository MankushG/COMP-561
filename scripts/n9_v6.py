"""v6 on both simulators, vs v5 (same statistic, k=7 seeds only)."""
import json, numpy as np
import v6
from common import RES
from loop_common import evaluate_method, parallel_run, compare, breakdown
est = json.loads((RES / "t1_estimate.json").read_text())
EVO = f"evo:kappa={round(est['kappa'], 2)},cpg={round(est['cpg_factor'], 2)}"
for tag, scheme, sets in (("old sim", "marginal", ("dev", "devval")), ("realistic sim", EVO, ("dev2", "devval2"))):
    a = evaluate_method(f"v6 [{tag}]", parallel_run(v6.build(scheme).search), sets)
    b = evaluate_method(f"v5 [{tag}]", parallel_run(v6.build(scheme, short=False).search), sets)
    for s in sets:
        compare(a[s], b[s], f"v6 vs v5 [{s}]")
    print("   v6:", breakdown(a[sets[0]], sets[0]))
    print("   v5:", breakdown(b[sets[0]], sets[0]))
