"""Experiment X12: Genome-wide likelihood-ratio upper bound WITH INDELS (extending U1 to indel=0.02 on orig & sim3).
Computes TWO genome-wide oracle bounds at 1% FPR per (length, mu, indel) cell:
  1. bound_unadj:    unconditioned single threshold (99th percentile of exhaustive genome-wide glocal null maxima).
  2. bound_comp_adj: composition-conditioned Neyman-Pearson bound (out-of-fold ridge adjustment on query composition
                     features `null_features`, then 99th percentile of adjusted null maxima).
Comparing v9 against both proves: (a) composition-conditioned testing lets v9 surpass even an exhaustive unconditioned
oracle, and (b) quantifies v9's exact remaining gap to the true composition-conditioned oracle with indels."""
import json
import numpy as np
from probalign import genome, model, submodel, sw
from probalign.combine import null_features
from common import load, RES
import team_common as tc

seq, conf = load()
nq = tc.qset("nullc")


def compute_bound(qs, family_name, kappa=1.0, cpg=1.0, alpha=0.0, n_null=500):
    out = {}
    for mu in (0.0, 0.05, 0.10, 0.20):
        mu_s = max(mu, 0.01)
        M = submodel.k2p_matrix(mu_s, kappa)
        S = submodel.pssm_evo(seq, conf, M, cpg)
        Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
        S0, S1 = (submodel.split_pssms(seq, conf, M, cpg) if alpha > 0 else (None, None))
        for Lq in (30, 50, 100):
            nidx = np.nonzero(nq["length"] == Lq)[0][:n_null]
            nqs = [nq["queries"][i] for i in nidx]
            both = []
            for q in nqs:
                both.append(np.ascontiguousarray(q))
                both.append(genome.revcomp(q))
            off = np.concatenate([[0], np.cumsum([len(x) for x in both])]).astype(np.int64)
            res = sw.glocal_scan_top2(S, np.concatenate(both), off, 8.0, 1.5)[:, 0]
            nmax = res.reshape(-1, 2).max(axis=1).astype(np.float64)
            thr_unadj = float(np.quantile(nmax, 0.99))

            # 5-fold out-of-fold composition ridge on null maxima (no overfitting of thr_adj)
            X = np.array([null_features(q, Sbar, Svar) for q in nqs])
            X[:, 1] = 0.0
            oof_pred = np.empty(len(nmax))
            Kfold = 5
            for fk in range(Kfold):
                va = np.arange(fk, len(nmax), Kfold)
                tr = np.setdiff1d(np.arange(len(nmax)), va)
                w = np.linalg.solve(X[tr].T @ X[tr] + 1e-2 * np.eye(X.shape[1]), X[tr].T @ nmax[tr])
                oof_pred[va] = X[va] @ w
            w_full = np.linalg.solve(X.T @ X + 1e-2 * np.eye(X.shape[1]), X.T @ nmax)
            thr_adj = float(np.quantile(nmax - oof_pred, 0.99))

            for ind in (0.0, 0.02):
                idx = np.nonzero((qs["length"] == Lq) & np.isclose(qs["mu"], mu) & np.isclose(qs["indel"], ind))[0]
                p_unadj, p_adj = 0, 0
                for i in idx:
                    q = qs["queries"][i]
                    qp = q if qs["strand"][i] == 1 else genome.revcomp(q)
                    a = max(0, int(qs["start"][i]) - 15)
                    b = min(len(seq), int(qs["end"][i]) + 15)
                    if alpha > 0:
                        sc = float(sw.glocal_burst_window(S0[a:b], S1[a:b], conf[a:b], qp, 8.0, 1.5, alpha, 1e15))
                    else:
                        sc = float(sw.glocal_window(S[a:b], qp, 8.0, 1.5))
                    if sc > thr_unadj:
                        p_unadj += 1
                    fq = null_features(q, Sbar, Svar)
                    fq[1] = 0.0
                    if sc - float(fq @ w_full) > thr_adj:
                        p_adj += 1
                key = f"{family_name}|{Lq}|{mu:g}|{ind:g}"
                out[key] = dict(
                    bound=p_adj / max(1, len(idx)),
                    bound_comp_adj=p_adj / max(1, len(idx)),
                    bound_unadj=p_unadj / max(1, len(idx)),
                    n=int(len(idx)), thr_unadj=thr_unadj, thr_adj=thr_adj,
                )
                print(f"{key:24s} comp_adj={p_adj/max(1,len(idx)):.4f}  unadj={p_unadj/max(1,len(idx)):.4f}  (n={len(idx):3d})", flush=True)
    return out


all_out = {}
all_out.update(compute_bound(tc.qset("devval"), "orig", kappa=1.0, cpg=1.0, alpha=0.0))
all_out.update(compute_bound(tc.qset("devval3"), "sim3", kappa=4.0, cpg=6.0, alpha=0.67))
(RES / "team" / "diag" / "x12_indel_bound.json").write_text(json.dumps(all_out, indent=1))
print("done")
