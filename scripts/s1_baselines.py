"""Loop iteration 0: baselines under the new primary score (sensitivity at 1% FPR), dev and devval."""
from probalign import blast
from common import load, make_searcher, SEEDINGS
from loop_common import evaluate_method, psearcher, compare, breakdown

seq, _ = load()
db = blast.make_db(seq)
M = {"BLAST-w7": lambda qs: blast.run_blast(db, qs, task="blastn-w7", evalue=1000.0, threads=10),
     "control ml-k7 ml local": psearcher(make_searcher("ml", 0.1, evalue=100.0, **SEEDINGS["ml-k7"])),
     "v1 local": psearcher(make_searcher("marginal", 0.1, evalue=100.0, **SEEDINGS["adapt-k7"])),
     "v2 glocal": psearcher(make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", **SEEDINGS["adapt-k7"]))}
R = {n: evaluate_method(n, r, ("dev", "devval")) for n, r in M.items()}
for s in ("dev", "devval"):
    compare(R["v2 glocal"][s], R["v1 local"][s], f"v2 vs v1 [{s}]")
    compare(R["v2 glocal"][s], R["BLAST-w7"][s], f"v2 vs BLAST [{s}]")
for n in R:
    print(n, breakdown(R[n]["dev"]))
