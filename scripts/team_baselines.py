"""Round 0: reference methods on every family's clean dev and validation sets (the starting leaderboard)."""
import numpy as np
import team_common as tc, final_method as fm
import v6
from probalign import metric, evaluate as ev

R = {"v7": tc.evaluate("v7", tc.v7)}
for n, f in fm.references().items():
    if n != "v7":
        R[n] = tc.evaluate(n, f)
R["BLAST-w7"] = tc.evaluate("BLAST-w7", fm.blast_runner, batch=True, null_key=lambda fam: "blast")
R["v7 local statistic"] = tc.evaluate("v7 local statistic", lambda fam: tc.v7(fam, rescore=None))

def hybrid(fam):
    """N17 hybrid: better of the glocal and local statistics, each minus its own 1%-FPR threshold."""
    G, Lc = tc.v7(fam), tc.v7(fam, rescore=None)
    TG = tc.calibrate("v7", tc.v7, fam)[:2]
    TL = tc.calibrate("v7 local statistic", lambda fam: tc.v7(fam, rescore=None), fam)[:2]
    def search(q):
        best = None
        for h, T in ((G(q), TG), (Lc(q), TL)):
            if len(h) == 0:
                continue
            h = h[:1].copy()
            h["score"] -= metric.threshold_for(len(q), *T)
            if best is None or h["score"][0] > best["score"][0]:
                best = h
        return best if best is not None else np.zeros(0, dtype=ev.HIT_DTYPE)
    return search
R["hybrid glocal/local (N17)"] = tc.evaluate("hybrid glocal-local N17", hybrid)
for n in R:
    if n == "v7":
        continue
    for s in R[n]:
        tc.compare(R["v7"][s], R[n][s], f"v7 vs {n} [{s}]")
tc.realised_fpr("v7", tc.v7, fams=("orig", "real", "sim3"))
