"""Item 1: does an evolutionary substitution model in the scorer help? v3 with Jukes-Cantor scores vs v3 with
Kimura scores (kappa estimated on train2) vs Kimura + CpG, on simulator-2 sets (dev2/devval2) and on the old
simulator (dev/devval). Also BLAST on the new sets."""
import json, sys
import numpy as np
from probalign import blast
from common import load, make_searcher, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, compare, breakdown

est = json.loads((RES / "t1_estimate.json").read_text())
k, f = round(est["kappa"], 2), round(est["cpg_factor"], 2)
SCH = {"v3 JC": "marginal", f"v3 K2P kappa={k}": f"evo:kappa={k}", f"v3 K2P kappa={k} + CpG x{f}": f"evo:kappa={k},cpg={f}", "v3 K2P true params (kappa=4, CpG x6)": "evo:kappa=4,cpg=6"}
sets = ("dev2", "devval2", "dev", "devval")
R = {}
for n, sch in SCH.items():
    se = make_searcher(sch, 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
    R[n] = evaluate_method(n if n != "v3 JC" else "v3 glocal+margin", psearcher(se), sets)
seq, _ = load()
db = blast.make_db(seq)
R["BLAST-w7"] = evaluate_method("BLAST-w7", lambda qs: blast.run_blast(db, qs, task="blastn-w7", evalue=1000.0, threads=10), sets)
names = list(SCH)
for s in sets:
    for n in names[1:]:
        compare(R[n][s], R["v3 JC"][s], f"{n} vs JC [{s}]")
    compare(R[names[2]][s], R[names[1]][s], f"CpG vs K2P [{s}]")
for n in (names[0], names[2]):
    print(n, "dev2:", breakdown(R[n]["dev2"], "dev2"))
