"""Experiment X15: Two principled Bayesian alignment-scoring extensions to v9:
  (A) Confidence-adaptive gap-open penalties: go(i) = max(2.0, go - gamma * (1 - conf[i])), directly
      motivated by R3's empirical finding of 3x indel enrichment at low-confidence ancestral sites
      on real human chr22 (26.74 vs 9.50 gap openings/kb).
  (B) Bayesian Forward glocal marginalization: log2-sum-exp over all gapped alignment paths (with
      length-scaled soft-clipping) instead of Viterbi max, summing alternative indel placements.
Evaluates both on orig (devval), sim3 (devval3), and real human chr22 (held-out anc >= 300 kb).
"""
import json, os, sys
os.environ.setdefault("TEAM_NPROC", "4")
from pathlib import Path
import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v6, team_common as tc
from probalign import blast, evaluate as ev, genome, metric, model, submodel, sw
from common import ROOT, RES, load
from loop_common import parallel_run

OUT = RES / "team" / "diag" / "x15_confgap_forward.json"
OUT.parent.mkdir(parents=True, exist_ok=True)
NEG = np.float32(-1e30)


@njit(cache=True)
def glocal_confgap_clip_window(S, conf, q, go, ge, clip, gamma_gap):
    """Soft-clipped glocal DP with position-specific confidence-adaptive gap-open penalty:
    go(i) = max(2.0, go - gamma_gap * (1.0 - min(conf[i], C_MAX))).
    Reduces identically to glocal_clip_window when gamma_gap == 0."""
    W, m = S.shape[0], len(q)
    ge1 = np.float32(ge)
    clipf = np.float32(clip)
    nclip = np.float32(-clip)
    cmax = np.float32(model.C_MAX)
    gg = np.float32(gamma_gap)
    go0 = np.float32(go)
    goe0 = np.float32(go + ge)

    H = np.empty(m + 1, dtype=np.float32)
    E = np.full(m + 1, NEG, dtype=np.float32)
    H[0] = np.float32(0.0)
    lead_m = NEG
    for j in range(1, m + 1):
        lead = -goe0 - ge1 * (j - 1)
        if j == m:
            lead_m = lead
        H[j] = lead if lead > nclip else nclip
    best = lead_m
    for i in range(W):
        ci = np.float32(conf[i])
        if ci > cmax:
            ci = cmax
        go_i = go0 - gg * (np.float32(1.0) - ci)
        if go_i < np.float32(2.0):
            go_i = np.float32(2.0)
        goe_i = go_i + ge1

        diag = np.float32(0.0)
        H[0] = np.float32(0.0)
        F = NEG
        for j in range(1, m + 1):
            e = max(H[j] - goe_i, E[j] - ge1)
            F = max(H[j - 1] - goe_i, F - ge1)
            h_align = diag + S[i, q[j - 1]]
            if e > h_align:
                h_align = e
            if F > h_align:
                h_align = F
            if j < m:
                sc = h_align - clipf
                if sc > best:
                    best = sc
            else:
                if h_align > best:
                    best = h_align
            diag = H[j]
            H[j] = h_align if h_align > nclip else nclip
            E[j] = e
    return float(best)


@njit(cache=True)
def glocal_forward_clip_window(S, q, go, ge, clip):
    """Bayesian Forward log2-sum-exp over all soft-clipped glocal alignments of q inside window S.
    Uses the fast linearly-interpolated _log2add LUT from probalign.sw."""
    W, m = S.shape[0], len(q)
    goe = np.float32(go + ge)
    gef = np.float32(ge)
    clipf = np.float32(clip)
    nclip = np.float32(-clip)
    # States from previous row i-1: M, E, F
    Mp = np.full(m + 1, NEG, dtype=np.float32)
    Ep = np.full(m + 1, NEG, dtype=np.float32)
    Fp = np.full(m + 1, NEG, dtype=np.float32)
    Mc = np.full(m + 1, NEG, dtype=np.float32)
    Ec = np.full(m + 1, NEG, dtype=np.float32)
    Fc = np.full(m + 1, NEG, dtype=np.float32)
    total = NEG
    for i in range(W):
        Mc[0] = NEG
        Ec[0] = NEG
        Fc[0] = NEG
        for j in range(1, m + 1):
            # Entering M(i, j): from previous cell (i-1, j-1) OR starting fresh at (i, j)
            prev_any = sw._log2add(Mp[j - 1], sw._log2add(Ep[j - 1], Fp[j - 1]))
            start_w = np.float32(0.0) if j == 1 else nclip
            enter_m = sw._log2add(prev_any, start_w)
            mc = enter_m + S[i, q[j - 1]]
            # Entering E(i, j): genome base against gap (from row i-1, col j)
            ec = sw._log2add(sw._log2add(Mp[j], Fp[j]) - goe, Ep[j] - gef)
            # Entering F(i, j): query base against gap (from row i, col j-1)
            fc = sw._log2add(sw._log2add(Mc[j - 1], Ec[j - 1]) - goe, Fc[j - 1] - gef)
            Mc[j] = mc
            Ec[j] = ec
            Fc[j] = fc
            # Exit to total partition function
            cell_any = sw._log2add(mc, sw._log2add(ec, fc))
            if j == m:
                total = sw._log2add(total, cell_any)
            else:
                total = sw._log2add(total, cell_any - clipf)
        for j in range(1, m + 1):
            Mp[j] = Mc[j]
            Ep[j] = Ec[j]
            Fp[j] = Fc[j]
    return float(total) - float(np.log2(max(1, W)))


class CustomRescoreWrapper:
    """Re-scores the top hits of a v9 LengthAdaptive searcher with a custom glocal function, then applies
    v9's null-composition adjustment (re-fitted cleanly on nullc for the custom score scale)."""
    def __init__(self, base_la, S, conf, mode, gamma_gap=0.0):
        self.base_la = base_la
        self.S = S
        self.conf = conf
        self.mode = mode
        self.gamma_gap = gamma_gap

    def search(self, q):
        q = np.ascontiguousarray(q, dtype=np.uint8)
        se = self.base_la.pick(len(q))
        hits = se.search(q)
        if len(hits) == 0:
            return hits
        L, m = self.S.shape[0], len(q)
        clip = 12.0 + 4.0 * np.log2(m / 50.0)
        rc = None
        hits = hits.copy()
        for h in hits:
            if h["strand"] == 1:
                qq = q
            else:
                rc = genome.revcomp(q) if rc is None else rc
                qq = rc
            pad = m - (h["qend"] - h["qstart"]) + se.rescore_pad
            a, b = max(0, h["gstart"] - pad), min(L, h["gend"] + pad)
            if self.mode == "confgap":
                h["score"] = glocal_confgap_clip_window(self.S[a:b], self.conf[a:b], qq, se.rescore_go, se.ge, clip, self.gamma_gap)
            elif self.mode == "forward":
                h["score"] = glocal_forward_clip_window(self.S[a:b], qq, se.rescore_go, se.ge, clip)
        return hits[np.argsort(-hits["score"], kind="stable")]


def eval_with_nulladj(name, wrapper, S, qs_eval, nq_fit, nq_cal):
    """Fit composition adjustment on nq_fit (shuffled clean nulls), calibrate 1% FPR on nq_cal, eval on qs_eval."""
    from probalign.combine import NullAdjusted, null_features
    runner_raw = parallel_run(wrapper.search, tc.NPROC)
    Sbar, Svar = S.mean(0).astype(float), S.var(0).astype(float)
    # Fit quick composition ridge per length in nq_fit (exact same bins as nullc: 30, 50, 100, 200)
    bins = np.array([30.0, 50.0, 100.0, 200.0])
    nh_fit = runner_raw(nq_fit["queries"])
    coefs = []
    for m in bins.astype(int):
        mask = nq_fit["length"] == m
        X, y = [], []
        for idx in np.where(mask)[0]:
            h = nh_fit[idx]
            if len(h):
                f = null_features(nq_fit["queries"][idx], Sbar, Svar)
                f[1] = 0.0
                X.append(f)
                y.append(h["score"][0])
        X = np.array(X)
        y = np.array(y)
        coefs.append(np.linalg.solve(X.T @ X + 1e-3 * np.eye(X.shape[1]), X.T @ y))
    adj = NullAdjusted(wrapper, Sbar, Svar, np.array(coefs), bins=bins, interp=True)
    runner = parallel_run(adj.search, tc.NPROC)
    nh_cal = runner(nq_cal["queries"])
    tops = {}
    for h, m in zip(nh_cal, nq_cal["length"]):
        tops.setdefault(int(m), []).append(h["score"].max() if len(h) else -np.inf)
    Ls, th = metric.calibrate_thresholds(tops, 0.01)
    hits = runner(qs_eval["queries"])
    sens = metric.sensitivity_at_fpr(hits, qs_eval["queries"], qs_eval, Ls, th)
    return sens, Ls, th, runner


def main():
    seq, conf = load()
    # Quick sanity check: confgap(gamma=0) == glocal_clip_window, and forward >= viterbi - log2(W)
    S_t = model.pssm_marginal(seq[:200], conf[:200], 0.1)
    q_t = seq[40:90].copy()
    v0 = float(sw.glocal_clip_window(S_t, q_t, 8.0, 1.5, 12.0))
    vc0 = glocal_confgap_clip_window(S_t, conf[:200], q_t, 8.0, 1.5, 12.0, 0.0)
    vf = glocal_forward_clip_window(S_t, q_t, 8.0, 1.5, 12.0)
    assert abs(v0 - vc0) < 1e-4, f"confgap(0) mismatch: {v0} vs {vc0}"
    assert vf >= v0 - np.log2(len(S_t)) - 1e-3, f"forward < viterbi-log2W: {vf} vs {v0}"
    print(f"Sanity check OK: viterbi={v0:.3f}, confgap(0)={vc0:.3f}, forward={vf:.3f}", flush=True)

    # Split nullc into half for nulladj fit and half for 1% FPR threshold (clean, zero leakage)
    nq = tc.qset("nullc")
    idx_a = np.arange(0, len(nq["queries"]), 2)
    idx_b = np.arange(1, len(nq["queries"]), 2)
    nq_fit = dict(queries=[nq["queries"][i] for i in idx_a], length=nq["length"][idx_a])
    nq_cal = dict(queries=[nq["queries"][i] for i in idx_b], length=nq["length"][idx_b])
    nq_val = tc.qset("nullval")
    nq_rev = tc.qset("nullrev")

    # Build real human chr22 held-out queries (anc >= 300 kb) using same syntenic pipeline
    hdata = json.loads((ROOT / "data" / "real_chr22" / "hg19_chr22.json").read_text())
    hseq_str = hdata["dna"][42000000 - int(hdata["start"]):].upper()
    W = 400
    aq, ah = [], []
    for p in range(0, len(hseq_str) - W, W):
        s = hseq_str[p:p + W]
        if all(c in "ACGT" for c in s):
            aq.append(genome.encode(s))
            ah.append(p)
    db = blast.make_db(seq)
    ahits = blast.run_blast(db, aq, task="blastn", evalue=1e-40, threads=4)
    raw = []
    for p, h in zip(ah, ahits):
        if len(h) and h[0]["strand"] == 1 and (h[0]["gend"] - h[0]["gstart"]) >= 280 and (h[0]["qend"] - h[0]["qstart"]) >= 280:
            if len(h) == 1 or h[0]["score"] - h[1]["score"] >= 50.0:
                raw.append((p, int(h[0]["gstart"]), int(h[0]["gend"]), int(h[0]["qstart"]), int(h[0]["qend"])))
    n = len(raw)
    gs = [x[1] for x in raw]
    dp = [1] * n
    prev = [-1] * n
    for i in range(n):
        for j in range(i):
            if gs[j] < gs[i] and dp[j] + 1 > dp[i]:
                dp[i] = dp[j] + 1
                prev[i] = j
    bi = int(np.argmax(dp))
    syn = []
    while bi >= 0:
        syn.append(raw[bi])
        bi = prev[bi]
    syn.reverse()
    S_ref = model.pssm_marginal(seq, conf, 0.1)
    rng = np.random.default_rng(20261204)
    P = {k: [] for k in ("queries", "start", "end", "strand", "length")}
    for p, g0, g1, q0, q1 in syn:
        if g0 < 300000:
            continue
        hwin = genome.encode(hseq_str[p:p + W])
        for Lq in (30, 50, 100, 200):
            if q1 - q0 < Lq + 20:
                continue
            mid = (q0 + q1) // 2
            a = mid - Lq // 2
            q_fwd = hwin[a:a + Lq].copy()
            wlo, whi = max(0, g0 - 10), min(len(seq), g1 + 10)
            sc, s0, s1, qq0, qq1 = sw.sw_align(S_ref[wlo:whi], q_fwd, 8.0, 1.5)
            if (qq1 - qq0) < 0.7 * Lq or (s1 - s0) < 0.5 * Lq:
                continue
            st = 1 if rng.random() < 0.5 else -1
            P["queries"].append(q_fwd if st == 1 else genome.revcomp(q_fwd))
            P["start"].append(wlo + s0)
            P["end"].append(wlo + s1)
            P["strand"].append(st)
            P["length"].append(Lq)
    qs_human = {k: (v if k == "queries" else np.array(v, dtype=np.int8 if k == "strand" else np.int64)) for k, v in P.items()}
    print(f"Real human eval queries: n={len(qs_human['queries'])}", flush=True)

    # Test sets: (label, scheme, qs_eval)
    r1_path = RES / "team" / "diag" / "r1_real_human.json"
    kappa_h, cpg_h = (3.13, 2.30)
    if r1_path.exists():
        r1 = json.loads(r1_path.read_text())
        kappa_h = float(r1["estimated_params"]["kappa_hat"])
        cpg_h = float(r1["estimated_params"]["cpg_factor"])

    real_scheme = f"evo:kappa={kappa_h:.2f},cpg={cpg_h:.2f}"

    fam_orig = tc.families()["orig"]
    fam_sim3 = tc.families()["sim3"]
    tasks = [
        ("orig_devval", fam_orig["scheme"], tc.qset("devval")),
        ("sim3_devval3", fam_sim3["scheme"], tc.qset("devval3")),
        ("real_human_chr22", real_scheme, qs_human),
    ]
    variants = [
        ("v9_viterbi", "confgap", 0.0),
        ("confgap_g2", "confgap", 2.0),
        ("confgap_g4", "confgap", 4.0),
        ("confgap_g6", "confgap", 6.0),
        ("forward_clip", "forward", 0.0),
    ]

    results = {}
    for tname, scheme, qs_e in tasks:
        print(f"\n=== {tname} (n={len(qs_e['queries'])}) ===", flush=True)
        base_la = v6.base_searcher(scheme, margin=0.0, prune=0.3, rescore="glocal", clip=(12.0, 4.0), use_banded=True)
        S = base_la.pick(100).S
        res_t = {}
        base_arr = None
        for vname, mode, gg in variants:
            w = CustomRescoreWrapper(base_la, S, conf, mode, gg)
            sens, Ls, th, runner = eval_with_nulladj(vname, w, S, qs_e, nq_fit, nq_cal)
            fpr_v = metric.false_positive_rate(runner(nq_val["queries"]), nq_val["queries"], Ls, th)
            fpr_r = metric.false_positive_rate(runner(nq_rev["queries"]), nq_rev["queries"], Ls, th)
            ind_s = float(sens[qs_e["indel"] > 0].mean()) if "indel" in qs_e else float("nan")
            s30 = float(sens[qs_e["length"] == 30].mean())
            if base_arr is None:
                base_arr = sens
                mc = (0, 0, 1.0)
            else:
                mc = ev.mcnemar(sens, base_arr)
            res_t[vname] = dict(sens=round(float(sens.mean()), 4), s30=round(s30, 4),
                                indel=round(ind_s, 4) if not np.isnan(ind_s) else None,
                                fpr_val=round(float(fpr_v), 4), fpr_rev=round(float(fpr_r), 4),
                                vs_v9=dict(wins=int(mc[0]), losses=int(mc[1]), p=float(mc[2]),
                                           delta=round(float(sens.mean() - base_arr.mean()), 4)))
            print(f"  {vname:15s}: sens={sens.mean():.4f} (30bp={s30:.4f}"
                  + (f", ind={ind_s:.4f}" if not np.isnan(ind_s) else "")
                  + f")  FPR val/rev={fpr_v:.4f}/{fpr_r:.4f}  vs v9: {mc[0]}/{mc[1]} p={mc[2]:.3g}", flush=True)
        results[tname] = res_t

    OUT.write_text(json.dumps(results, indent=2))
    print(f"\nwrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
