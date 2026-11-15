"""Item 5: leave-one-out ablation of v7 (= v6 without the uniqueness margin) on both simulators (dev + validation sets), sensitivity at 1% FPR."""
import json, numpy as np
import v6
from common import RES, save
from loop_common import evaluate_method, parallel_run, compare
est = json.loads((RES / "t1_estimate.json").read_text())
EVO = f"evo:kappa={round(est['kappa'], 2)},cpg={round(est['cpg_factor'], 2)}"
out = {}
for tag, scheme, sets in (("old sim", "marginal", ("dev", "devval")), ("realistic sim", EVO, ("dev2", "devval2"))):
    V = {"v7 full": dict(), "- null adjustment": dict(nulladj=False), "+ uniqueness margin (= v6)": dict(margin=0.5), "- glocal re-rank (local scores)": dict(rescore=None),
         "- short-query seeds (k=7 everywhere)": dict(short=False), "- adaptive wildcard": dict(wildcard=False),
         "- uncertainty model (ML-sequence scores)": dict(scheme="ml")}
    if scheme != "marginal":
        V["- evolutionary model (Jukes-Cantor)"] = dict(scheme="marginal")
    R = {}
    for name, kw in V.items():
        kw = dict(kw)
        sch = kw.pop("scheme", scheme)
        kw.setdefault("margin", 0.0)
        nm = {"v7 full": f"abl6 [{tag}] - uniqueness margin", "+ uniqueness margin (= v6)": f"v6 [{tag}]"}.get(name, f"abl7 [{tag}] {name}")
        R[name] = evaluate_method(nm, parallel_run(v6.build(sch, **kw).search), sets)
    for s in sets:
        for name in list(V)[1:]:
            r = compare(R["v7 full"][s], R[name][s], f"[{tag}/{s}] v7 vs '{name}'")
            out[f"{tag}|{s}|{name}"] = dict(v7=float(R["v7 full"][s].mean()), variant=float(R[name][s].mean()), mcnemar=r)
save("n11_ablation.json", out)
