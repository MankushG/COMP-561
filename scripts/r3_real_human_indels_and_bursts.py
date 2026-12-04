"""Real-biology empirical characterization R3: measure calibration of boreoeutherian ancestral confidences,
empirical indel enrichment at low-confidence ancestral sites, empirical lag-1..5 mismatch autocorrelation,
and CpG / Ti/Tv rates directly from real human chr22 (hg19:42,000,000-43,100,000) syntenic alignments."""
import json, sys
from pathlib import Path
import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probalign import blast, genome, model, submodel, sw
from common import ROOT, RES, load

OUT = RES / "team" / "diag" / "r3_real_human_empirical.json"
OUT.parent.mkdir(parents=True, exist_ok=True)


@njit(cache=True)
def sw_traceback_ops(S, q, go, ge):
    """Local Gotoh alignment returning aligned pairs: ops array of (g_idx, q_idx) where -1 denotes a gap."""
    W, m = S.shape[0], len(q)
    NEG = np.float32(-1e30)
    H = np.zeros((W + 1, m + 1), dtype=np.float32)
    E = np.full((W + 1, m + 1), NEG, dtype=np.float32)
    F = np.full((W + 1, m + 1), NEG, dtype=np.float32)
    pH = np.zeros((W + 1, m + 1), dtype=np.uint8)
    pE = np.zeros((W + 1, m + 1), dtype=np.uint8)
    pF = np.zeros((W + 1, m + 1), dtype=np.uint8)
    goe = np.float32(go + ge)
    gef = np.float32(ge)
    best = np.float32(0.0)
    bi, bj = 0, 0
    for i in range(1, W + 1):
        for j in range(1, m + 1):
            a = H[i - 1, j] - goe
            b = E[i - 1, j] - gef
            if b > a:
                E[i, j] = b
                pE[i, j] = 1
            else:
                E[i, j] = a
            a = H[i, j - 1] - goe
            b = F[i, j - 1] - gef
            if b > a:
                F[i, j] = b
                pF[i, j] = 1
            else:
                F[i, j] = a
            h = H[i - 1, j - 1] + S[i - 1, q[j - 1]]
            p = 1
            if E[i, j] > h:
                h = E[i, j]
                p = 2
            if F[i, j] > h:
                h = F[i, j]
                p = 3
            if h < 0:
                h = np.float32(0.0)
                p = 0
            H[i, j] = h
            pH[i, j] = p
            if h > best:
                best = h
                bi, bj = i, j
    # Traceback
    ops_g = np.empty(W + m + 2, dtype=np.int32)
    ops_q = np.empty(W + m + 2, dtype=np.int32)
    n = 0
    i, j, st = bi, bj, 0
    while i > 0 and j > 0:
        if st == 0:
            p = pH[i, j]
            if p == 0:
                break
            elif p == 1:
                ops_g[n] = i - 1
                ops_q[n] = j - 1
                n += 1
                i -= 1
                j -= 1
            elif p == 2:
                st = 1
            else:
                st = 2
        elif st == 1:
            ops_g[n] = i - 1
            ops_q[n] = -1
            n += 1
            ext = pE[i, j]
            i -= 1
            if ext == 0:
                st = 0
        else:
            ops_g[n] = -1
            ops_q[n] = j - 1
            n += 1
            ext = pF[i, j]
            j -= 1
            if ext == 0:
                st = 0
    # Reverse
    og = ops_g[:n][::-1].copy()
    oq = ops_q[:n][::-1].copy()
    return float(best), og, oq


def main():
    seq, conf = load()
    L_anc = len(seq)
    hdata = json.loads((ROOT / "data" / "real_chr22" / "hg19_chr22.json").read_text())
    h_offset = 42000000 - int(hdata["start"])
    hseq_str = hdata["dna"][h_offset:].upper()

    # Build unambiguous syntenic 400-bp anchors
    W = 400
    anchors_q, anchors_hpos = [], []
    for p in range(0, len(hseq_str) - W, W):
        s = hseq_str[p:p + W]
        if all(c in "ACGT" for c in s):
            anchors_q.append(genome.encode(s))
            anchors_hpos.append(p)
    db = blast.make_db(seq)
    ahits = blast.run_blast(db, anchors_q, task="blastn", evalue=1e-40, threads=4)
    raw_anc = []
    for p, h in zip(anchors_hpos, ahits):
        if len(h) == 0:
            continue
        h0 = h[0]
        if h0["strand"] != 1 or (h0["gend"] - h0["gstart"]) < 280 or (h0["qend"] - h0["qstart"]) < 280:
            continue
        if len(h) > 1 and h0["score"] - h[1]["score"] < 50.0:
            continue
        raw_anc.append((p, int(h0["gstart"]), int(h0["gend"])))
    n = len(raw_anc)
    gs = [x[1] for x in raw_anc]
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
        syn.append(raw_anc[bi])
        bi = prev[bi]
    syn.reverse()

    S_ref = model.pssm_marginal(seq, conf, 0.1)

    # Confidence bins: [0,0.7), [0.7,0.9), [0.9,0.99), [0.99,1.0]
    bins = [(0.0, 0.70, "<0.70"), (0.70, 0.90, "0.70-0.90"), (0.90, 0.99, "0.90-0.99"), (0.99, 1.01, ">=0.99")]
    b_sites = [0] * len(bins)
    b_mm = [0] * len(bins)
    b_gap_open = [0] * len(bins)
    b_gap_cols = [0] * len(bins)
    b_conf_sum = [0.0] * len(bins)

    # Autocorrelation of mismatch residual (mm_t - E[mm_t | c_t, mu]) across aligned columns
    lag_num = np.zeros(5)
    lag_den = np.zeros(5)
    lag_raw_num = np.zeros(5)
    lag_raw_den = np.zeros(5)
    lag_unc_num = np.zeros(5)
    lag_unc_den = np.zeros(5)

    def flush(run_mm, run_c):
        """Add one gap-free run of aligned columns to the lag-1..5 autocorrelation sums."""
        if len(run_mm) > 6:
            arr_m = np.array(run_mm, dtype=np.float64)
            arr_c = np.array(run_c, dtype=np.float64)
            # Expected mismatch probability under mu=0.0843 and independent ancestral error:
            # p_match = c*(1-mu) + (1-c)*mu/3  => p_mm = 1 - p_match
            mu0 = 0.0843
            exp_mm = 1.0 - (arr_c * (1.0 - mu0) + (1.0 - arr_c) * (mu0 / 3.0))
            res = arr_m - exp_mm
            for lag in range(1, 6):
                lag_num[lag - 1] += float(np.sum(res[:-lag] * res[lag:]))
                lag_den[lag - 1] += float(np.sqrt(np.sum(res[:-lag] ** 2) * np.sum(res[lag:] ** 2)))
                # Raw mismatch correlation
                rm = arr_m - arr_m.mean()
                lag_raw_num[lag - 1] += float(np.sum(rm[:-lag] * rm[lag:]))
                lag_raw_den[lag - 1] += float(np.sqrt(np.sum(rm[:-lag] ** 2) * np.sum(rm[lag:] ** 2)))
                # Conditional on both sites uncertain (c < 0.95)
                u = (arr_c[:-lag] < 0.95) & (arr_c[lag:] < 0.95)
                if u.sum() >= 2:
                    lag_unc_num[lag - 1] += float(np.sum(res[:-lag][u] * res[lag:][u]))
                    lag_unc_den[lag - 1] += float(np.sum(res[:-lag][u] ** 2) + np.sum(res[lag:][u] ** 2)) * 0.5

    # Also measure real empirical mu at c>=0.99 first
    all_aligned_cols = 0
    total_gaps = 0
    total_gap_len = 0
    for p, g0, g1 in syn:
        q = genome.encode(hseq_str[p:p + W])
        wlo, whi = max(0, g0 - 15), min(L_anc, g1 + 15)
        sc, og, oq = sw_traceback_ops(S_ref[wlo:whi], q, 8.0, 1.5)
        if len(og) < 250:
            continue
        in_gap = False
        prev_g = -1
        # Collect match/mismatch sequence along ungapped runs for autocorrelation
        run_mm = []
        run_c = []
        for k in range(len(og)):
            gi, qi = int(og[k]), int(oq[k])
            if gi >= 0 and qi >= 0:
                if in_gap:
                    in_gap = False
                gabs = wlo + gi
                c = float(min(conf[gabs], model.C_MAX))
                mm = 0 if seq[gabs] == q[qi] else 1
                all_aligned_cols += 1
                for bi_idx, (lo, hi, _) in enumerate(bins):
                    if lo <= c < hi:
                        b_sites[bi_idx] += 1
                        b_mm[bi_idx] += mm
                        b_conf_sum[bi_idx] += c
                        break
                run_mm.append(mm)
                run_c.append(c)
                prev_g = gabs
            else:
                # Gap column: attribute to nearest ancestral position
                gabs = (wlo + gi) if gi >= 0 else (prev_g if prev_g >= 0 else wlo)
                c = float(min(conf[gabs], model.C_MAX))
                total_gap_len += 1
                for bi_idx, (lo, hi, _) in enumerate(bins):
                    if lo <= c < hi:
                        b_gap_cols[bi_idx] += 1
                        if not in_gap:
                            b_gap_open[bi_idx] += 1
                        break
                if not in_gap:
                    total_gaps += 1
                    in_gap = True
                # flush ungapped run for autocorrelation
                flush(run_mm, run_c)
                run_mm, run_c = [], []
        # the last gap-free run of each anchor ends without a gap; flush it too (bug fix 2026-12-04, A1)
        flush(run_mm, run_c)

    print(f"\n=== REAL HUMAN CHR22 EMPIRICAL CALIBRATION & INDEL ENRICHMENT (aligned cols={all_aligned_cols:,}, gaps={total_gaps:,}) ===")
    bin_rows = []
    mu_hi = b_mm[-1] / max(1, b_sites[-1])
    for bi_idx, (lo, hi, lbl) in enumerate(bins):
        n_s = b_sites[bi_idx]
        mean_c = b_conf_sum[bi_idx] / max(1, n_s)
        obs_mm = b_mm[bi_idx] / max(1, n_s)
        pred_mm = 1.0 - (mean_c * (1.0 - mu_hi) + (1.0 - mean_c) * (mu_hi / 3.0))
        gap_per_kb = 1000.0 * b_gap_open[bi_idx] / max(1, n_s)
        gap_col_pct = 100.0 * b_gap_cols[bi_idx] / max(1, n_s)
        row = dict(bin=lbl, n_sites=n_s, mean_conf=round(mean_c, 4), obs_mm=round(obs_mm, 4),
                   pred_mm=round(pred_mm, 4), gap_open_per_kb=round(gap_per_kb, 2), gap_cols_pct=round(gap_col_pct, 2))
        bin_rows.append(row)
        print(f"  conf {lbl:10s}: n={n_s:7d}  mean_c={mean_c:.3f}  obs_mm={obs_mm:.4f} (pred={pred_mm:.4f})  "
              f"gap_open={gap_per_kb:5.2f}/kb  gap_cols={gap_col_pct:5.2f}%")

    print("\n=== REAL HUMAN CHR22 MISMATCH AUTOCORRELATION (lags 1..5) ===")
    ac = {}
    for lag in range(1, 6):
        r_res = float(lag_num[lag - 1] / max(1e-12, lag_den[lag - 1]))
        r_raw = float(lag_raw_num[lag - 1] / max(1e-12, lag_raw_den[lag - 1]))
        r_unc = float(lag_unc_num[lag - 1] / max(1e-12, lag_unc_den[lag - 1]))
        ac[f"lag{lag}"] = dict(residual_r=round(r_res, 4), raw_r=round(r_raw, 4), uncertain_res_r=round(r_unc, 4))
        print(f"  lag {lag}: residual_r={r_res:+.4f}  raw_mm_r={r_raw:+.4f}  uncertain(c<0.95)_res_r={r_unc:+.4f}")

    out = dict(n_anchors=len(syn), aligned_cols=all_aligned_cols, total_gaps=total_gaps,
               total_gap_len=total_gap_len, mean_gap_len=round(total_gap_len / max(1, total_gaps), 2),
               mu_high_conf=round(mu_hi, 4), conf_bins=bin_rows, autocorr=ac)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
