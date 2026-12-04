"""Diagnostic D2: Stress tests of frozen v9 vs v7 vs control vs BLAST-w7 on clean dev intervals:
(A) Confidence mis-calibration (conf_gamma in {0.5, 1.0, 2.0})
(B) Extreme chimeric flank fractions (flank in {0.0, 0.2, 0.4, 0.6, 0.7} on 35-bp homologous cores)."""
import json, os
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
import team_common as tc, final_method as fm
from probalign import chimera, evaluate as ev, metric, regions, simulate
from common import load, RES

seq, conf = load()
iv = tc.allowed_intervals()
fam = tc.families()["orig"]

METHODS = {
    "v9 (Bayesian clip + Markov burst + banded)": (fm.FINAL, False, None),
    "v7": (tc.v7, False, None),
    "control (ML sequence, k=7, local)": (fm.references()["control (ML sequence, k=7, local)"], False, "fixed"),
    "NCBI blastn word 7": (fm.blast_runner, True, "blast"),
}
SHORT = {"v9 (Bayesian clip + Markov burst + banded)": "v9", "v7": "v7",
         "control (ML sequence, k=7, local)": "control", "NCBI blastn word 7": "BLAST-w7"}
RUNNERS = {}
for name, (fac, batch, nk) in METHODS.items():
    Ls, th, run = tc.calibrate(name, fac, fam, owner="final4", batch=batch, null_key=nk)
    run = run or tc._runner(fac, fam, batch)
    RUNNERS[SHORT[name]] = (Ls, th, run)


def eval_all(qs, tag):
    row = {}
    for name, (Ls, th, run) in RUNNERS.items():
        hits = run(qs["queries"])
        s = metric.sensitivity_at_fpr(hits, qs["queries"], qs, Ls, th)
        row[name] = dict(sens=float(s.mean()), ci=ev.wilson_ci(s.sum(), len(s)), n=len(s))
    print(f"[{tag:18s}] " + "  ".join(f"{k}={v['sens']:.4f}" for k, v in row.items()), flush=True)
    return row


out = {"miscal": {}, "flank": {}}

# A. Confidence mis-calibration (30/50/100 bp x mu 0.05/0.10/0.20, 100/cell = 900 queries per gamma)
for gi, gamma in enumerate((0.5, 1.0, 2.0)):
    rng = np.random.default_rng(7300 + gi)
    P = {k: [] for k in ("queries", "start", "end", "strand")}
    for Lq in (30, 50, 100):
        for mu in (0.05, 0.10, 0.20):
            for _ in range(100):
                reg = regions.sample_interval(iv, Lq, rng)
                q = simulate.simulate_queries(seq, conf, 1, Lq, rng, region=reg, mu=mu, conf_gamma=gamma)
                P["queries"] += q["queries"]
                for k in ("start", "end", "strand"):
                    P[k].append(q[k])
    qs = {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}
    out["miscal"][str(gamma)] = eval_all(qs, f"gamma={gamma}")

# B. Flank fraction sweep (35-bp homologous core at mu=0.10 + random flank = 0..70% of total query, 400 queries each)
for fi, fr in enumerate((0.0, 0.2, 0.4, 0.6, 0.7)):
    rng = np.random.default_rng(7400 + fi)
    P = {k: [] for k in ("queries", "start", "end", "strand")}
    for _ in range(400):
        reg = regions.sample_interval(iv, 35, rng)
        q = simulate.simulate_queries(seq, conf, 1, 35, rng, region=reg, mu=0.10)
        seq_q = q["queries"][0] if fr == 0.0 else chimera.add_flank(q["queries"][0], fr, rng)[0]
        P["queries"].append(seq_q)
        for k in ("start", "end", "strand"):
            P[k].append(q[k])
    qs = {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}
    out["flank"][str(fr)] = eval_all(qs, f"flank={int(fr*100)}%")

(RES / "team" / "diag" / "d2_robustness_v9.json").write_text(json.dumps(out, indent=1))
print("done")
