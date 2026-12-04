"""Real-biology benchmark R1: real human chr22 (hg19:42,000,000-43,000,000) queries mapped to the
boreoeutherian ancestral genome (data/chr22.maf.ancestors.42000000.complete.boreo.{fa,conf}.txt).
1. Anchors unambiguous syntenic 400-bp human windows (E <= 1e-40, unique top hit margin >= 50 bits, monotonic
   syntenic chain) to establish ground-truth ancestral coordinates for central short queries (30, 50, 100, 200 bp).
2. Splits syntenic anchors spatially: first half (anc < 300 kb) for truth-free estimation of (kappa, CpG, alpha);
   second half (anc >= 300 kb) for held-out evaluation of v9, ablations, v7, control, and BLAST-w7 at 1% FPR."""
import json, os, time
os.environ.setdefault("TEAM_NPROC", "4")
import numpy as np
import v6, team_common as tc, final_method as fm
from probalign import blast, evaluate as ev, genome, metric, model, submodel, sw
from common import ROOT, RES, load
from loop_common import parallel_run

def human_query_sets():
    seq, conf = load()
    L_anc = len(seq)
    hdata = json.loads((ROOT / "data" / "real_chr22" / "hg19_chr22.json").read_text())
    # hg19_chr22.json starts at 41,900,000; ancestor starts at 42,000,000
    h_offset = 42000000 - int(hdata["start"])
    hseq_str = hdata["dna"][h_offset:].upper()
    print(f"Real human chr22 slice: hg19:42,000,000..{int(hdata['end']):,} (len={len(hseq_str):,})", flush=True)

    # Step 1: Build unambiguous syntenic 400-bp anchors every 400 bp across human chr22
    STEP = 400
    W = 400
    anchors_q, anchors_hpos = [], []
    for p in range(0, len(hseq_str) - W, STEP):
        s = hseq_str[p:p + W]
        if all(c in "ACGT" for c in s):
            anchors_q.append(genome.encode(s))
            anchors_hpos.append(p)

    db = blast.make_db(seq)
    ahits = blast.run_blast(db, anchors_q, task="blastn", evalue=1e-40, threads=4)

    # Keep only unique + strand anchors (margin >= 50 bits over any 2nd hit, span >= 280 bp)
    raw_anc = []
    for p, q, h in zip(anchors_hpos, anchors_q, ahits):
        if len(h) == 0:
            continue
        h0 = h[0]
        if h0["strand"] != 1 or (h0["gend"] - h0["gstart"]) < 280 or (h0["qend"] - h0["qstart"]) < 280:
            continue
        if len(h) > 1 and h0["score"] - h[1]["score"] < 50.0:
            continue
        raw_anc.append((p, int(h0["gstart"]), int(h0["gend"]), int(h0["qstart"]), int(h0["qend"]), float(h0["score"])))

    # Enforce strict monotonic synteny (longest increasing subsequence on gstart) to drop any dispersed repeat
    n_raw = len(raw_anc)
    gstarts = [x[1] for x in raw_anc]
    dp = [1] * n_raw
    prev = [-1] * n_raw
    for i in range(n_raw):
        for j in range(i):
            if gstarts[j] < gstarts[i] and dp[j] + 1 > dp[i]:
                dp[i] = dp[j] + 1
                prev[i] = j
    best_i = int(np.argmax(dp))
    syntenic = []
    while best_i >= 0:
        syntenic.append(raw_anc[best_i])
        best_i = prev[best_i]
    syntenic.reverse()
    print(f"Syntenic 400-bp anchors: {len(syntenic)} / {len(anchors_q)} windows "
          f"(anc span {syntenic[0][1]:,}..{syntenic[-1][2]:,} / {L_anc:,})", flush=True)

    # Step 2: Extract real short queries (30, 50, 100, 200 bp) from inside the aligned portion of each anchor,
    # using local Gotoh alignment of the short slice ONLY inside its known 400-bp syntenic anchor to locate truth [ts, te).
    S_ref = model.pssm_marginal(seq, conf, 0.1)
    rng = np.random.default_rng(20261204)
    SPLIT = 300000  # first half (<300 kb) for truth-free parameter estimation; second half (>=300 kb) for evaluation

    def extract_queries(anc_list):
        P = {k: [] for k in ("queries", "start", "end", "strand", "length")}
        for p, g0, g1, q0, q1, _ in anc_list:
            hwin = genome.encode(hseq_str[p:p + W])
            for Lq in (30, 50, 100, 200):
                # Take central Lq bp inside the aligned human range [q0, q1)
                if q1 - q0 < Lq + 20:
                    continue
                mid = (q0 + q1) // 2
                a = mid - Lq // 2
                q_fwd = hwin[a:a + Lq].copy()
                # Locate exact ground-truth interval inside the known syntenic anchor [g0-10, g1+10)
                wlo, whi = max(0, g0 - 10), min(L_anc, g1 + 10)
                sc, s0, s1, qq0, qq1 = sw.sw_align(S_ref[wlo:whi], q_fwd, 8.0, 1.5)
                # Require the central short slice to align cleanly inside its syntenic anchor (not a primate-specific insertion)
                if (qq1 - qq0) < 0.7 * Lq or (s1 - s0) < 0.5 * Lq:
                    continue
                strand = 1 if rng.random() < 0.5 else -1
                P["queries"].append(q_fwd if strand == 1 else genome.revcomp(q_fwd))
                P["start"].append(wlo + s0)
                P["end"].append(wlo + s1)
                P["strand"].append(strand)
                P["length"].append(Lq)
        return {k: (v if k == "queries" else np.array(v, dtype=np.int8 if k == "strand" else np.int64)) for k, v in P.items()}

    anc_est = [x for x in syntenic if x[2] < SPLIT]
    anc_eval = [x for x in syntenic if x[1] >= SPLIT]
    qs_est = extract_queries(anc_est)
    qs_eval = extract_queries(anc_eval)
    print(f"Real human queries extracted: est={len(qs_est['queries'])} (anc<300kb), eval={len(qs_eval['queries'])} (anc>=300kb)", flush=True)
    for Lq in (30, 50, 100, 200):
        print(f"  eval L={Lq:3d}bp: n={(qs_eval['length']==Lq).sum()}", flush=True)

    return seq, conf, syntenic, qs_est, qs_eval


def main():
    seq, conf, syntenic, qs_est, qs_eval = human_query_sets()
    L_anc = len(seq)
    # Step 3: Truth-free parameter estimation on real human queries (est half ONLY)
    fam_jc = dict(name="real_human_est", scheme="marginal", burst_alpha=0.0)
    Ls_jc, th_jc, _ = tc.calibrate("v9 (Bayesian clip + Markov burst + banded)", fm.FINAL, fam_jc, owner="final4")
    hits_est = parallel_run(tc.v9(fam_jc), tc.NPROC)(qs_est["queries"])

    cpg_mask = np.zeros(L_anc, dtype=bool)
    cpg_mask[:-1] |= (seq[:-1] == 1) & (seq[1:] == 2)
    cpg_mask[1:] |= (seq[1:] == 2) & (seq[:-1] == 1)
    cnt = np.zeros((2, 3))
    kept = []
    n_conf, mm_conf = 0, 0
    for q, h in zip(qs_est["queries"], hits_est):
        m = len(q)
        if len(h) == 0 or h[0]["score"] < metric.threshold_for(m, Ls_jc, th_jc) + 10.0:
            continue
        h0 = h[0]
        if h0["gend"] - h0["gstart"] != m or h0["qend"] - h0["qstart"] != m:
            continue
        qq = q if h0["strand"] == 1 else genome.revcomp(q)
        g = seq[h0["gstart"]:h0["gend"]]
        c = np.minimum(conf[h0["gstart"]:h0["gend"]], model.C_MAX)
        ok = c >= 0.99
        if ok.any():
            kind = np.where(qq == g, 0, np.where(qq == submodel.TS[g], 1, 2))
            np.add.at(cnt, (cpg_mask[h0["gstart"]:h0["gend"]].astype(int)[ok], kind[ok]), 1)
            n_conf += int(ok.sum())
            mm_conf += int((qq[ok] != g[ok]).sum())
        kept.append((qq != g, c))

    (n0, ts0, tv0), (n1, ts1, tv1) = cnt
    mu_hat = mm_conf / max(1, n_conf)
    kappa_hat = float(2.0 * ts0 / max(1.0, tv0))
    cpg_hat = float((ts1 / max(1.0, cnt[1].sum())) / max(1e-9, ts0 / max(1.0, cnt[0].sum())))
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
    alpha_hat = float(np.clip(num / max(1e-9, den), 0.0, 0.95))
    alpha_use = round(alpha_hat, 2) if alpha_hat >= 0.05 else 0.0
    scheme_real = f"evo:kappa={kappa_hat:.2f},cpg={cpg_hat:.2f}"
    print(f"\n=== REAL HUMAN CHR22 ESTIMATED PARAMETERS (truth-free, n_q={len(kept)}, pairs={npairs}) ===", flush=True)
    print(f"  mu_hat={mu_hat:.4f}  kappa_hat={kappa_hat:.2f}  cpg_factor={cpg_hat:.2f}  alpha_hat={alpha_hat:.3f} (use {alpha_use:.2f})", flush=True)

    # Step 4: Evaluate v9 (real-estimated), ablations, v7, control, and BLAST-w7 on held-out real human queries (anc>=300kb)
    fam_h = dict(name="real_human", scheme=scheme_real, burst_alpha=alpha_use)
    METHODS = {
        "v9 (real-estimated)": (fm.FINAL, False, None),
        "v9 - Markov burst": (lambda f: tc.v9(f, burst_alpha=0.0), False, None),
        "v9 - evolutionary (JC)": (lambda f: tc.v9(f, scheme="marginal"), False, None),
        "v9 - uncertainty (ML)": (lambda f: tc.v9(f, scheme="ml", burst_alpha=0.0), False, "fixed"),
        "v9 - glocal (local)": (lambda f: tc.v9(f, rescore=None), False, None),
        "v7 (real-estimated)": (tc.v7, False, None),
        "control (ML k=7 local)": (fm.references()["control (ML sequence, k=7, local)"], False, "fixed"),
        "NCBI blastn word 7": (fm.blast_runner, True, "blast"),
    }
    res = {"estimates": dict(mu_hat=mu_hat, kappa_hat=kappa_hat, cpg_hat=cpg_hat, alpha_hat=alpha_hat,
                             alpha_used=alpha_use, queries_used=len(kept), pairs_used=npairs,
                             n_anchors=len(syntenic), n_est=len(qs_est["queries"]), n_eval=len(qs_eval["queries"])),
           "methods": {}}
    SENS = {}
    for name, (fac, batch, nk) in METHODS.items():
        owner = "final4" if name in ("NCBI blastn word 7", "control (ML sequence, k=7, local)") else "real_human"
        cal_name = "control (ML sequence, k=7, local)" if name == "control (ML k=7 local)" else name
        if name == "control (ML k=7 local)":
            owner = "final4"
        Ls, th, run = tc.calibrate(cal_name, fac, fam_h, owner=owner, batch=batch, null_key=nk)
        run = run or tc._runner(fac, fam_h, batch)
        hits = run(qs_eval["queries"])
        s = metric.sensitivity_at_fpr(hits, qs_eval["queries"], qs_eval, Ls, th)
        raw = np.array([p["top1"] for p in ev.evaluate(hits, qs_eval)[1]])
        SENS[name] = s
        byL = {str(L): round(float(s[qs_eval["length"] == L].mean()), 4) for L in (30, 50, 100, 200)}
        res["methods"][name] = dict(sens=float(s.mean()), ci=ev.wilson_ci(s.sum(), len(s)), raw_top1=float(raw.mean()), by_length=byL)
        print(f"{name:26s} sens@1%FPR={s.mean():.4f} [{res['methods'][name]['ci'][0]:.4f},{res['methods'][name]['ci'][1]:.4f}] "
              f"raw={raw.mean():.4f}  byL={byL}", flush=True)

    print("\nPaired McNemar on REAL HUMAN chr22 (v9 vs each):", flush=True)
    for name, s in SENS.items():
        if name == "v9 (real-estimated)":
            continue
        r = ev.mcnemar(SENS["v9 (real-estimated)"], s)
        res["methods"][name]["vs_v9"] = r
        print(f"  v9 vs {name:26s}: {r[0]:4d} / {r[1]:4d}  p={r[2]:.3g}  delta={SENS['v9 (real-estimated)'].mean() - s.mean():+.4f}", flush=True)

    out_f = RES / "team" / "diag" / "r1_real_human.json"
    out_f.parent.mkdir(parents=True, exist_ok=True)
    out_f.write_text(json.dumps(res, indent=1, default=float))
    print("done")


if __name__ == "__main__":
    main()
