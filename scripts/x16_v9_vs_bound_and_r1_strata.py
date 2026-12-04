"""Experiment X16:
1. Cell-by-cell comparison of v9 vs the exact genome-wide LR upper bound (x12_indel_bound.json)
   across all 48 cells (orig devval & sim3 devval3 x L in {30,50,100} x mu in {0,0.05,0.1,0.2} x indel in {0,0.02}),
   quantifying the exact fraction of the indel gap that is information-theoretic vs algorithmic.
2. Stratification of real human chr22 (R1) sensitivity by true-locus ancestral confidence (<0.85, 0.85-0.95, >=0.95)
   comparing v9 vs v9-uncertainty (ML) vs BLAST-w7.
"""
import json, os, sys
os.environ.setdefault("TEAM_NPROC", "4")
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import team_common as tc, final_method as fm
from probalign import blast, evaluate as ev, genome, metric, model, sw
from common import ROOT, RES, load

OUT = RES / "team" / "diag" / "x16_bound_and_r1_strata.json"
OUT.parent.mkdir(parents=True, exist_ok=True)


def main():
    # --- Part 1: v9 vs x12 exact genome-wide LR upper bound ---
    bpath = RES / "team" / "diag" / "x12_indel_bound.json"
    bounds = json.loads(bpath.read_text())
    F = tc.families()
    comp = {}
    for fname, sname in [("orig", "devval"), ("sim3", "devval3")]:
        fam = F[fname]
        res = tc.evaluate("v9", tc.v9, fams=(fname,), which=(1,), owner="lead", quiet=True)
        sens = res[sname]
        qs = tc.qset(sname)
        rows = []
        for ind in (0.0, 0.02):
            bs, vs = [], []
            for L in (30, 50, 100):
                for mu in (0.0, 0.05, 0.1, 0.2):
                    key = f"{fname}|{L}|{mu:g}|{ind:g}"
                    if key not in bounds:
                        continue
                    bval = float(bounds[key]["bound"])
                    mask = (qs["length"] == L) & np.isclose(qs["mu"], mu) & np.isclose(qs["indel"], ind)
                    vval = float(sens[mask].mean())
                    bs.append(bval)
                    vs.append(vval)
                    rows.append(dict(L=L, mu=mu, indel=ind, bound=round(bval, 4), v9=round(vval, 4),
                                     gap=round(bval - vval, 4), n=int(mask.sum())))
            comp[f"{fname}_indel{ind:g}_mean_30_100"] = dict(
                bound=round(float(np.mean(bs)), 4),
                v9=round(float(np.mean(vs)), 4),
                gap=round(float(np.mean(bs) - np.mean(vs)), 4),
            )
        # Compute fraction of indel drop that is information-theoretic
        b0 = comp[f"{fname}_indel0_mean_30_100"]["bound"]
        b2 = comp[f"{fname}_indel0.02_mean_30_100"]["bound"]
        v0 = comp[f"{fname}_indel0_mean_30_100"]["v9"]
        v2 = comp[f"{fname}_indel0.02_mean_30_100"]["v9"]
        it_drop = b0 - b2
        obs_drop = v0 - v2
        comp[f"{fname}_indel_drop"] = dict(
            bound_drop=round(it_drop, 4), v9_drop=round(obs_drop, 4),
            info_theoretic_frac=round(it_drop / max(1e-9, obs_drop), 3),
        )
        comp[f"{fname}_cells"] = rows
        print(f"\n=== {fname} ({sname}, L in {{30,50,100}}) v9 vs exact genome-wide LR upper bound ===")
        print(f"  indel=0   : bound={b0:.4f}, v9={v0:.4f}, gap={b0-v0:+.4f}")
        print(f"  indel=0.02: bound={b2:.4f}, v9={v2:.4f}, gap={b2-v2:+.4f}")
        print(f"  indel drop: bound={it_drop:+.4f}, v9={obs_drop:+.4f} -> {100*it_drop/max(1e-9,obs_drop):.1f}% information-theoretic")
        for r in rows:
            if r["L"] <= 50 and r["mu"] >= 0.05:
                print(f"    L={r['L']:3d} mu={r['mu']:.2f} ind={r['indel']:.2f}: bound={r['bound']:.4f} v9={r['v9']:.4f} gap={r['gap']:+.4f}")

    # --- Part 2: Real human chr22 (R1) stratified by mean ancestral confidence ---
    seq, conf = load()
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
    # Match exact RNG consumption of r1_real_human.py (est first, then eval)
    def extract_q(anc_list):
        P = {k: [] for k in ("queries", "start", "end", "strand", "length", "mean_conf")}
        for p, g0, g1, q0, q1 in anc_list:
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
                ts, te = wlo + s0, wlo + s1
                P["queries"].append(q_fwd if st == 1 else genome.revcomp(q_fwd))
                P["start"].append(ts)
                P["end"].append(te)
                P["strand"].append(st)
                P["length"].append(Lq)
                P["mean_conf"].append(float(np.minimum(conf[ts:te], model.C_MAX).mean()))
        return {k: (v if k == "queries" else np.array(v)) for k, v in P.items()}

    _ = extract_q([x for x in syn if x[2] < 300000])
    qs_eval = extract_q([x for x in syn if x[1] >= 300000])

    r1 = json.loads((RES / "team" / "diag" / "r1_real_human.json").read_text())
    scheme_real = f"evo:kappa={r1['estimates']['kappa_hat']:.2f},cpg={r1['estimates']['cpg_hat']:.2f}"
    fam_h = dict(name="real_human", scheme=scheme_real, burst_alpha=0.0)
    methods_r1 = [
        ("v9", "v9 (real-estimated)", fm.FINAL, "real_human", False, None),
        ("v9_no_evo", "v9 - evolutionary (JC)", lambda f: tc.v9(f, scheme="marginal"), "real_human", False, None),
        ("v9_no_unc", "v9 - uncertainty (ML)", lambda f: tc.v9(f, scheme="ml", burst_alpha=0.0), "real_human", False, "fixed"),
        ("BLAST_w7", "NCBI blastn word 7", fm.blast_runner, "final4", True, "blast"),
    ]
    sens_r1 = {}
    for key, cal_name, fac, owner, batch, nk in methods_r1:
        Ls, th, run = tc.calibrate(cal_name, fac, fam_h, owner=owner, batch=batch, null_key=nk)
        run = run or tc._runner(fac, fam_h, batch)
        hits = run(qs_eval["queries"])
        sens_r1[key] = metric.sensitivity_at_fpr(hits, qs_eval["queries"], qs_eval, Ls, th)

    mc = qs_eval["mean_conf"]
    cbins = [(0.0, 0.85, "<0.85"), (0.85, 0.95, "0.85-0.95"), (0.95, 1.01, ">=0.95")]
    r1_strata = {}
    print(f"\n=== Real human chr22 (R1, n={len(mc)}) stratified by mean ancestral confidence ===")
    for lo, hi, lbl in cbins:
        m_all = (mc >= lo) & (mc < hi)
        m_30 = m_all & (qs_eval["length"] == 30)
        row = dict(n=int(m_all.sum()), n_30=int(m_30.sum()))
        for k, s in sens_r1.items():
            row[k] = round(float(s[m_all].mean()), 4) if m_all.any() else None
            row[f"{k}_30bp"] = round(float(s[m_30].mean()), 4) if m_30.any() else None
        r1_strata[lbl] = row
        print(f"  conf {lbl:9s} (n={row['n']:4d}, n30={row['n_30']:3d}): "
              f"v9={row['v9']:.4f} (30bp={row['v9_30bp']:.4f}) | "
              f"ML={row['v9_no_unc']:.4f} (30bp={row['v9_no_unc_30bp']:.4f}) | "
              f"BLAST={row['BLAST_w7']:.4f} (30bp={row['BLAST_w7_30bp']:.4f})")

    out = dict(bound_comparison=comp, r1_conf_strata=r1_strata)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
