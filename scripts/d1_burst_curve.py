"""Diagnostic D1: Markov burst-error correlation sweep (rho in {0, 0.3, 0.6, 0.8, 0.95}) on clean dev intervals.
Tests (a) how accurately the truth-free method-of-moments estimator alpha_hat tracks true AR(1) copula rho, and
(b) how sensitivity@1%FPR of v9 (with estimated alpha_hat) compares to independent columns (alpha=0) as rho varies.
Uses clean allowed_intervals() only; zero tuning."""
import json, os
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
import v6, team_common as tc
from probalign import evaluate as ev, genome, metric, model, simulate3
from common import load, RES
from loop_common import parallel_run

seq, conf = load()
iv = tc.allowed_intervals()
tab = simulate3.origin_tables(seq)
fam = tc.families()["sim3"]
scheme = fam["scheme"]


def gen_set(rho, n_per_cell, seed):
    rng = np.random.default_rng(seed)
    P = {k: [] for k in ("queries", "start", "end", "strand", "length", "mu", "indel")}
    for Lq in (30, 50, 100):
        for mu in (0.05, 0.10, 0.20):
            qs = simulate3.simulate_queries3(seq, conf, n_per_cell, Lq, rng, iv, tables=tab,
                                             mu=mu, kappa=4.0, cpg_factor=6.0, indel=0.0, rho=rho)
            P["queries"] += qs["queries"]
            for k in ("start", "end", "strand"):
                P[k].append(qs[k])
            P["length"].append(np.full(n_per_cell, Lq))
            P["mu"].append(np.full(n_per_cell, mu))
            P["indel"].append(np.zeros(n_per_cell))
    return {k: (v if k == "queries" else np.concatenate(v)) for k, v in P.items()}


def estimate_alpha_on(qs, se_fn, Ls, th):
    hits = parallel_run(se_fn, tc.NPROC)(qs["queries"])
    n_conf, mm_conf, kept = 0, 0, []
    for q, h in zip(qs["queries"], hits):
        m = len(q)
        if len(h) == 0 or h[0]["score"] < metric.threshold_for(m, Ls, th) + 10.0:
            continue
        h0 = h[0]
        if h0["gend"] - h0["gstart"] != m or h0["qend"] - h0["qstart"] != m:
            continue
        qq = q if h0["strand"] == 1 else genome.revcomp(q)
        g = seq[h0["gstart"]:h0["gend"]]
        c = np.minimum(conf[h0["gstart"]:h0["gend"]], model.C_MAX)
        hi = c >= 0.99
        n_conf += int(hi.sum())
        mm_conf += int((qq[hi] != g[hi]).sum())
        kept.append((qq != g, c))
    mu_hat = mm_conf / max(1, n_conf)
    delta = 1.0 - 4.0 * mu_hat / 3.0
    num, den, npairs = 0.0, 0.0, 0
    for mm, c in kept:
        e = 1.0 - c
        p = e * (1.0 - mu_hat / 3.0) + c * mu_hat
        u = (c[:-1] < 0.90) & (c[1:] < 0.90)
        if not u.any():
            continue
        y0, y1 = mm[:-1][u].astype(float) - p[:-1][u], mm[1:][u].astype(float) - p[1:][u]
        e0, e1 = e[:-1][u], e[1:][u]
        num += float((y0 * y1).sum())
        den += float((delta * delta * (np.minimum(e0, e1) - e0 * e1)).sum())
        npairs += int(u.sum())
    return float(np.clip(num / max(1e-9, den), 0.0, 0.95)), mu_hat, len(kept), npairs


# Base independent v9 (alpha=0)
fn0 = lambda f: tc.v9(f, burst_alpha=0.0)
Ls0, th0, r0 = tc.calibrate("d1_v9_a0", fn0, fam, owner="diag")
r0 = r0 or tc._runner(fn0, fam, False)
se_est = tc.v9(fam, burst_alpha=0.0)

out = {}
for idx, rho in enumerate((0.0, 0.3, 0.6, 0.8, 0.95)):
    qs_est = gen_set(rho, n_per_cell=120, seed=7100 + idx)
    a_hat, mu_hat, nq_u, npairs = estimate_alpha_on(qs_est, se_est, Ls0, th0)
    a_use = round(a_hat, 2) if a_hat >= 0.05 else 0.0
    qs_ev = gen_set(rho, n_per_cell=200, seed=7200 + idx)
    h0 = r0(qs_ev["queries"])
    s0 = metric.sensitivity_at_fpr(h0, qs_ev["queries"], qs_ev, Ls0, th0)
    if a_use > 0.0:
        fnb = lambda f, au=a_use: tc.v9(f, burst_alpha=au)
        Lsb, thb, rb = tc.calibrate(f"d1_v9_a{a_use:g}", fnb, fam, owner="diag")
        rb = rb or tc._runner(fnb, fam, False)
        hb = rb(qs_ev["queries"])
        sb = metric.sensitivity_at_fpr(hb, qs_ev["queries"], qs_ev, Lsb, thb)
    else:
        sb = s0
    mc = ev.mcnemar(sb, s0)
    m30 = qs_ev["length"] == 30
    out[str(rho)] = dict(rho=rho, alpha_hat=a_hat, alpha_used=a_use, mu_hat=mu_hat, pairs=npairs,
                         indep=float(s0.mean()), burst=float(sb.mean()),
                         indep_30=float(s0[m30].mean()), burst_30=float(sb[m30].mean()),
                         mcnemar=mc, n=len(s0))
    print(f"rho={rho:4.2f}: alpha_hat={a_hat:.3f} (used {a_use:.2f}) | indep={s0.mean():.4f} burst={sb.mean():.4f} "
          f"(30bp: {s0[m30].mean():.4f}->{sb[m30].mean():.4f}) paired={mc[0]}/{mc[1]} p={mc[2]:.3g}", flush=True)

(RES / "team" / "diag" / "d1_burst_curve.json").write_text(json.dumps(out, indent=1))
print("done")
