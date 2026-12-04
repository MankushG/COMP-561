"""Experiment X13: Calibrated E-values and mapping posteriors (MAPQ) directly on v9's composition-adjusted
soft-clipped glocal scores (fixing REPORT_PLAN Limitation #9).
1. Fits Gumbel E-value parameters (lam, K) on v9's adjusted null scores (nullc) and evaluates calibration out-of-sample
   on nullval (shuffled) and nullrev (reversed genomic).
2. Fits an isotonic posterior calibrator P(correct | score, margin) on clean dev queries and evaluates ECE / Brier /
   reliability bins out-of-sample on clean devval."""
import json, os
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
from scipy.optimize import minimize
import team_common as tc, final_method as fm
from probalign import evaluate as ev, rerank
from common import RES
from loop_common import parallel_run

fam = tc.families()["orig"]
fn = fm.FINAL(fam)
run = parallel_run(fn, tc.NPROC)

# 1. Fit Gumbel tail directly on v9's composition-adjusted scores on nullc
nq_c = tc.qset("nullc")
nh_c = run(nq_c["queries"])
sc_c = np.array([h["score"][0] if len(h) else np.nan for h in nh_c])
ok_c = np.isfinite(sc_c)
xs = sc_c[ok_c]

# Fit Gumbel P(S <= x) = exp(-exp(-(x - mu)/beta)) -> E(x) = exp(-(x - mu)/beta)
def gumbel_nll(theta):
    mu, lnb = theta
    b = np.exp(lnb)
    z = (xs - mu) / b
    return float((lnb + z + np.exp(-z)).sum())

r = minimize(gumbel_nll, [xs.mean(), np.log(max(1.0, xs.std() * np.sqrt(6) / np.pi))], method="Nelder-Mead")
g_mu, g_beta = float(r.x[0]), float(np.exp(r.x[1]))
print(f"v9 adjusted-score Gumbel fit (nullc, n={len(xs)}): mu={g_mu:.3f}, beta={g_beta:.3f} (lam={1/g_beta:.4f}/bit)", flush=True)

def v9_evalue(s):
    return np.exp(-(np.asarray(s, dtype=np.float64) - g_mu) / g_beta)

# Peaks-Over-Threshold (POT) right-tail exponential fit on top 10% of nullc scores (Pickands-Balkema-de Haan)
# Avoids bulk left-tail truncation bias that makes full-sample Gumbel overly conservative at E <= 0.01.
pot_p = 0.10
pot_u = float(np.quantile(xs, 1.0 - pot_p))
exc = xs[xs > pot_u] - pot_u
pot_lam = 1.0 / float(exc.mean())
pot_mu = pot_u + np.log(pot_p) / pot_lam
print(f"v9 adjusted-score POT right-tail fit (top 10%, u={pot_u:.3f}, n={len(exc)}): lam={pot_lam:.4f}/bit, mu_eff={pot_mu:.3f}", flush=True)

def v9_pot_evalue(s):
    return np.exp(-pot_lam * (np.asarray(s, dtype=np.float64) - pot_mu))

cal_out = {
    "gumbel": dict(mu=g_mu, beta=g_beta, lam=1.0 / g_beta, n_fit=int(len(xs))),
    "pot_tail": dict(u=pot_u, lam=pot_lam, mu_eff=pot_mu, p_tail=pot_p, n_fit=int(len(exc))),
    "evalue_check": {},
    "pot_evalue_check": {},
}
for ns in ("nullval", "nullrev"):
    nq = tc.qset(ns)
    nh = run(nq["queries"])
    s = np.array([h["score"][0] if len(h) else -1e9 for h in nh])
    for key_out, fn_e, label in [("evalue_check", v9_evalue, "Gumbel"), ("pot_evalue_check", v9_pot_evalue, "POT-tail")]:
        evs = fn_e(s)
        row = {}
        for thr in (0.01, 0.05, 0.1, 0.5, 1.0):
            obs = float((evs <= thr).mean())
            exp = float(1.0 - np.exp(-thr))
            row[str(thr)] = dict(expected=round(exp, 4), observed=round(obs, 4), ratio=round(obs / exp, 2))
        cal_out[key_out][ns] = row
        print(f"{label:8s} E-value [{ns:7s}]: " + "  ".join(f"E<={t}: {v['observed']:.4f} ({v['ratio']}x)" for t, v in row.items()), flush=True)

# 2. Calibrated mapping posterior (MAPQ) on v9 adjusted score + margin (fit on dev, verify on devval)
def collect_xy(s_name):
    qs = tc.qset(s_name)
    hs = run(qs["queries"])
    X, y = [], []
    for i, h in enumerate(hs):
        if len(h) == 0:
            continue
        sc0 = float(h["score"][0])
        mrg = float(min(sc0 - h["score"][1], 25.0)) if len(h) > 1 else 25.0
        ok = 1.0 if ev.is_correct(h[0]["gstart"], h[0]["gend"], h[0]["strand"], qs["start"][i], qs["end"][i], qs["strand"][i]) else 0.0
        X.append([sc0, mrg])
        y.append(ok)
    return np.array(X), np.array(y)

X_tr, y_tr = collect_xy("dev")
X_va, y_va = collect_xy("devval")
# Analytic single-hit posterior from v9 E-value: p_raw = 1 / (1 + E(s0))
p_raw_va = 1.0 / (1.0 + v9_evalue(X_va[:, 0]))
# Logistic + isotonic posterior using (v9 score, runner-up margin)
mdl = rerank.fit_logistic(X_tr, y_tr, l2=0.5)
p_log_tr = rerank.predict_logistic(mdl, X_tr)
p_log_va = rerank.predict_logistic(mdl, X_va)
iso = rerank.fit_isotonic(p_log_tr, y_tr)
p_iso_va = rerank.predict_isotonic(iso, p_log_va)

def ece_brier(p, y, nbins=10):
    brier = float(np.mean((p - y) ** 2))
    edges = np.linspace(0, 1, nbins + 1)
    ece, bins = 0.0, []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (p >= a) & (p <= b if b == 1.0 else p < b)
        if m.sum() == 0:
            continue
        acc, conf_m = float(y[m].mean()), float(p[m].mean())
        ece += (m.sum() / len(y)) * abs(acc - conf_m)
        bins.append(dict(range=[round(a, 1), round(b, 1)], n=int(m.sum()), pred=round(conf_m, 4), emp=round(acc, 4)))
    return dict(ece=round(ece, 4), brier=round(brier, 5), bins=bins)

cal_out["posterior_devval"] = {
    "analytic_v9_evalue": ece_brier(p_raw_va, y_va),
    "logistic_score_margin": ece_brier(p_log_va, y_va),
    "isotonic_score_margin": ece_brier(p_iso_va, y_va),
}
for k, v in cal_out["posterior_devval"].items():
    print(f"Posterior devval [{k:22s}]: ECE={v['ece']:.4f}  Brier={v['brier']:.5f}", flush=True)

(RES / "team" / "diag" / "x13_calibrated_stats.json").write_text(json.dumps(cal_out, indent=1))
print("done")
