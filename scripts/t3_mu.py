"""Follow-up to the bound (U1): does matching the scorer divergence to the query help once the margin is used?
v3 with mu_s in {0.05, 0.2}; multi-mu (calibrated max) + margin; and an ORACLE-mu version (uses the true mu of
each query - not a legal method, only to measure how much knowing mu is worth)."""
import numpy as np
from probalign.combine import MultiMuGlocal
from common import make_searcher, get_pssm, SEEDINGS, RES
from loop_common import evaluate_method, psearcher, parallel_run, compare, breakdown, qset
from probalign import metric, evaluate as ev

base = {s: np.load(RES / "loop" / f"v3_glocal+margin__{s}.npz")["sens"] for s in ("dev", "devval")}
R = {}
SE = {}
for mu in (0.05, 0.2):
    SE[mu] = make_searcher("marginal", mu, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
    R[mu] = evaluate_method(f"v3 mu_s={mu:g}", psearcher(SE[mu]), ("dev", "devval"))
    for s in ("dev", "devval"):
        compare(R[mu][s], base[s], f"mu_s={mu} vs v3 [{s}]")
    print("  ", breakdown(R[mu]["dev"]))
print("v3 (mu_s=0.1):", breakdown(base["dev"]))
# oracle-mu: per query pick the result of the searcher whose mu_s is closest to the true mu
for s in ("dev", "devval"):
    q = qset(s)
    pick = np.where(q["mu"] <= 0.05, R[0.05][s], np.where(q["mu"] >= 0.2, R[0.2][s], base[s]))
    print(f"ORACLE-mu (not a legal method) [{s}]: {pick.mean():.4f}")
    compare(pick, base[s], f"oracle-mu vs v3 [{s}]")
# legal: multi-mu with margin: each mu's v3 score minus its own threshold, take the best
def thr(name):
    z = np.load(RES / "loop" / f"{name}__null.npz")
    return z["Ls"], z["th"]
T = {0.05: thr("v3_mu_s=0.05"), 0.1: thr("v3_glocal+margin"), 0.2: thr("v3_mu_s=0.2")}
SE[0.1] = make_searcher("marginal", 0.1, evalue=100.0, rescore="glocal", margin_w=0.5, **SEEDINGS["adapt-k7"])
for m in SE.values():
    m.search(np.zeros(40, dtype=np.uint8))
def best_of(mus):
    def fn(q):
        best = None
        for mu in mus:
            h = SE[mu].search(q)
            if len(h) == 0:
                continue
            h = h[:1].copy()
            h["score"] -= metric.threshold_for(len(q), *T[mu])
            if best is None or h["score"][0] > best["score"][0]:
                best = h
        return best if best is not None else np.zeros(0, dtype=ev.HIT_DTYPE)
    return fn
for mus in ((0.1, 0.2), (0.05, 0.1, 0.2)):
    r = evaluate_method(f"best-of v3 searchers mu_s={mus}", parallel_run(best_of(mus)), ("dev", "devval"))
    for s in ("dev", "devval"):
        compare(r[s], base[s], f"best-of {mus} vs v3 [{s}]")
    print("  ", breakdown(r["dev"]))
