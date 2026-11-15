"""Item 5: leave-one-out ablation of v6 on both simulators (dev + validation sets), sensitivity at 1% FPR."""
import json, numpy as np
import v6
from common import RES, save
from loop_common import evaluate_method, parallel_run, compare
est = json.loads((RES / "t1_estimate.json").read_text())
EVO = f"evo:kappa={round(est['kappa'], 2)},cpg={round(est['cpg_factor'], 2)}"
out = {}
for tag, scheme, sets in (("old sim", "marginal", ("dev", "devval")), ("realistic sim", EVO, ("dev2", "devval2"))):
    V = {"v6 full": dict(), "- null adjustment": dict(nulladj=False), "- uniqueness margin": dict(margin=0.0), "- glocal re-rank (local scores)": dict(rescore=None),
         "- short-query seeds (k=7 everywhere)": dict(short=False), "- adaptive wildcard": dict(wildcard=False),
         "- uncertainty model (ML-sequence scores)": dict(scheme="ml")}
    if scheme != "marginal":
        V["- evolutionary model (Jukes-Cantor)"] = dict(scheme="marginal")
    R = {}
    for name, kw in V.items():
        kw = dict(kw)
        sch = kw.pop("scheme", scheme)
        nm = f"v6 [{tag}]" if name == "v6 full" else f"abl6 [{tag}] {name}"
        R[name] = evaluate_method(nm, parallel_run(v6.build(sch, **kw).search), sets)
    for s in sets:
        for name in list(V)[1:]:
            r = compare(R["v6 full"][s], R[name][s], f"[{tag}/{s}] v6 vs '{name}'")
            out[f"{tag}|{s}|{name}"] = dict(v6=float(R["v6 full"][s].mean()), variant=float(R[name][s].mean()), mcnemar=r)
save("n10_ablation.json", out)
