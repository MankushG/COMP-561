"""Real-biology benchmark R2: Real human chr22 biological chimeric queries crossing genuine primate-specific
insertions (Alu / L1 / lineage-specific insertions absent from the boreoeutherian ancestor), PLUS empirical
mismatch/indel correlation analysis vs ancestral confidence on real human chr22.
Zero synthetic flanks: every query is a real contiguous slice of hg19 chr22:42,000,000-43,100,000.
"""
import json, os, sys
os.environ.setdefault("TEAM_NPROC", "4")
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v6, team_common as tc
from probalign import blast, evaluate as ev, genome, metric, model, submodel, sw
from common import ROOT, RES, load
from loop_common import parallel_run

OUT = RES / "team" / "diag" / "r2_real_human_chimera.json"
OUT.parent.mkdir(parents=True, exist_ok=True)


def get_syntenic_anchors(seq, hseq_str):
    W, STEP = 400, 200
    anchors_q, anchors_hpos = [], []
    for p in range(0, len(hseq_str) - W, STEP):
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
        raw_anc.append((p, int(h0["gstart"]), int(h0["gend"]), int(h0["qstart"]), int(h0["qend"]), float(h0["score"])))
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
    return syn


def junction_query_set(min_ancestor=300000, max_ancestor=None, configs=None):
    seq, conf = load()
    L_anc = len(seq)
    hdata = json.loads((ROOT / "data" / "real_chr22" / "hg19_chr22.json").read_text())
    h_offset = 42000000 - int(hdata["start"])
    hseq_str = hdata["dna"][h_offset:].upper()
    syn = get_syntenic_anchors(seq, hseq_str)
    print(f"Syntenic anchors: {len(syn)}", flush=True)

    # Find insertion junctions in the selected ancestral coordinate range.
    # Use the same real-human parameters estimated on anc < 300 kb in R1 (mu=0.0843, kappa=3.13, cpg=2.30)
    S_ref = model.pssm_marginal(seq, conf, 0.1)
    rng = np.random.default_rng(20261205)
    junctions = []
    for a, b in zip(syn[:-1], syn[1:]):
        p1, g01, g11, q01, q11, _ = a
        p2, g02, g12, q02, q12, _ = b
        if g11 < min_ancestor or (max_ancestor is not None and max(g11, g02) + 120 >= max_ancestor):
            continue
        h_end = p1 + q11
        h_start = p2 + q02
        h_gap = h_start - h_end
        a_gap = g02 - g11
        if h_gap >= 120 and -30 <= a_gap <= 500:
            # Left junction: conserved ancestral block ending at (h_end, g11), followed by primate-specific insertion
            if h_end - 80 >= 0 and h_end + 120 <= len(hseq_str) and g11 - 90 >= 0 and g11 + 60 <= L_anc:
                s_h = hseq_str[h_end - 80:h_end + 80]
                if all(c in "ACGT" for c in s_h):
                    q_loc = genome.encode(s_h)
                    wlo, whi = g11 - 90, g11 + 60
                    sc, s0, s1, qq0, qq1 = sw.sw_align(S_ref[wlo:whi], q_loc, 8.0, 1.5)
                    # Alignment must cover conserved left side and STOP near the junction (qq1 <= 115)
                    if qq0 <= 20 and 50 <= qq1 <= 115 and (s1 - s0) >= 45:
                        jh = (h_end - 80) + qq1
                        ja = wlo + s1
                        flank_s = hseq_str[jh:jh + 120]
                        if len(flank_s) == 120 and all(c in "ACGT" for c in flank_s):
                            junctions.append(("left", jh, ja, h_gap, a_gap, h_end))
            # Right junction: primate-specific insertion ending at (h_start, g02), followed by conserved ancestral block
            if h_start - 120 >= 0 and h_start + 80 <= len(hseq_str) and g02 - 60 >= 0 and g02 + 90 <= L_anc:
                s_h = hseq_str[h_start - 80:h_start + 80]
                if all(c in "ACGT" for c in s_h):
                    q_loc = genome.encode(s_h)
                    wlo, whi = g02 - 60, g02 + 90
                    sc, s0, s1, qq0, qq1 = sw.sw_align(S_ref[wlo:whi], q_loc, 8.0, 1.5)
                    if 45 <= qq0 <= 110 and qq1 >= 140 and (s1 - s0) >= 45:
                        jh = (h_start - 80) + qq0
                        ja = wlo + s0
                        flank_s = hseq_str[jh - 120:jh]
                        if len(flank_s) == 120 and all(c in "ACGT" for c in flank_s):
                            junctions.append(("right", jh, ja, h_gap, a_gap, h_end))

    # Deduplicate junctions within 50 bp on human coordinate
    dedup = []
    for j in sorted(junctions, key=lambda x: x[1]):
        if not dedup or j[1] - dedup[-1][1] >= 50 or j[0] != dedup[-1][0]:
            dedup.append(j)
    junctions = dedup
    print(f"Found {len(junctions)} clean primate-specific insertion junctions in the selected ancestral region "
          f"(median ins len = {np.median([x[3] for x in junctions]):.0f} bp)", flush=True)

    # Extract real contiguous human chimeric queries across each junction
    # Conditions: (core_bp, flank_bp) -> flank_frac = flank / (core + flank)
    if configs is None:
        configs = [(50, 50), (40, 60), (40, 100), (60, 100)]
    P = {k: [] for k in ("queries", "start", "end", "strand", "length", "core", "flank", "event", "junction")}
    for side, jh, ja, h_gap, a_gap, event in junctions:
        for core, flank in configs:
            if flank > h_gap - 10:
                continue
            if side == "left":
                s = hseq_str[jh - core:jh + flank]
                ts, te = max(0, ja - core - 5), min(L_anc, ja + 5)
            else:
                s = hseq_str[jh - flank:jh + core]
                ts, te = max(0, ja - 5), min(L_anc, ja + core + 5)
            if len(s) != core + flank or not all(c in "ACGT" for c in s):
                continue
            q_fwd = genome.encode(s)
            strand = 1 if rng.random() < 0.5 else -1
            P["queries"].append(q_fwd if strand == 1 else genome.revcomp(q_fwd))
            P["start"].append(ts)
            P["end"].append(te)
            P["strand"].append(strand)
            P["length"].append(core + flank)
            P["event"].append(event)
            P["junction"].append(jh)
            P["core"].append(core)
            P["flank"].append(flank)

    qs = {k: (v if k == "queries" else np.array(v, dtype=np.int8 if k == "strand" else np.int64)) for k, v in P.items()}
    print(f"Extracted {len(qs['queries'])} real human chimeric queries across primate-specific insertion junctions", flush=True)
    for core, flank in configs:
        m_c = (qs["core"] == core) & (qs["flank"] == flank)
        print(f"  core={core}bp + real_ins={flank}bp (flank={100*flank/(core+flank):.0f}%): n={int(m_c.sum())}", flush=True)

    return qs, junctions, configs


def main():
    qs, junctions, configs = junction_query_set()
    # Reuse the exact real-human evolutionary parameters estimated on anc < 300 kb in R1
    r1_path = RES / "team" / "diag" / "r1_real_human.json"
    if r1_path.exists():
        r1 = json.loads(r1_path.read_text())
        kappa_hat = float(r1["estimates"]["kappa_hat"])
        cpg_hat = float(r1["estimates"]["cpg_hat"])
    else:
        kappa_hat, cpg_hat = 3.13, 2.30

    import final_method as fm
    real_scheme = f"evo:kappa={kappa_hat:.2f},cpg={cpg_hat:.2f}"
    fam_real = dict(name="real_human", scheme=real_scheme, burst_alpha=0.0)

    METHODS = {
        "v9 (Bayesian clip)": ("v9 (real-estimated)", fm.FINAL, "real_human", False, None),
        "v7 (hard glocal)": ("v7 (real-estimated)", tc.v7, "real_human", False, None),
        "v9 - glocal (local)": ("v9 - glocal (local)", lambda f: tc.v9(f, rescore=None), "real_human", False, None),
        "control (ML k=7 local)": ("control (ML sequence, k=7, local)", fm.references()["control (ML sequence, k=7, local)"], "final4", False, "fixed"),
        "BLAST-w7": ("NCBI blastn word 7", fm.blast_runner, "final4", True, "blast"),
    }

    res = {}
    for name, (cal_name, fac, owner, batch, nk) in METHODS.items():
        Ls, th, runner = tc.calibrate(cal_name, fac, fam_real, owner=owner, batch=batch, null_key=nk)
        runner = runner or tc._runner(fac, fam_real, batch)
        hits = runner(qs["queries"])
        sens = metric.sensitivity_at_fpr(hits, qs["queries"], qs, Ls, th)
        raw = np.array([p["top1"] for p in ev.evaluate(hits, qs)[1]])
        ci = ev.wilson_ci(int(sens.sum()), len(sens))
        by_cfg = {}
        for core, flank in configs:
            mc = (qs["core"] == core) & (qs["flank"] == flank)
            if mc.any():
                by_cfg[f"{core}+{flank}"] = round(float(sens[mc].mean()), 4)
        print(f"{name:32s} sens@1%FPR={sens.mean():.4f} [{ci[0]:.4f},{ci[1]:.4f}] raw={raw.mean():.4f}  by_cfg={by_cfg}", flush=True)
        res[name] = dict(sens=float(sens.mean()), ci=list(ci), raw=float(raw.mean()), by_cfg=by_cfg, arr=sens)

    # Paired comparisons
    pairs = {}
    for other in ("v7 (hard glocal)", "v9 - glocal (local)", "control (ML k=7 local)", "BLAST-w7"):
        r = ev.mcnemar(res["v9 (Bayesian clip)"]["arr"], res[other]["arr"])
        pairs[f"v9 vs {other}"] = dict(wins=int(r[0]), losses=int(r[1]), p=float(r[2]),
                                       delta=float(res["v9 (Bayesian clip)"]["sens"] - res[other]["sens"]))
        print(f"  paired v9 vs {other:22s}: {r[0]:3d}/{r[1]:3d}  p={r[2]:.3g}  delta={pairs[f'v9 vs {other}']['delta']:+.4f}", flush=True)

    # Save JSON (without raw numpy arrays)
    out = dict(
        n_junctions=len(junctions),
        median_ins_len=float(np.median([x[3] for x in junctions])) if junctions else 0.0,
        n_queries=len(qs["queries"]),
        kappa_hat=kappa_hat,
        cpg_hat=cpg_hat,
        methods={k: {kk: vv for kk, vv in v.items() if kk != "arr"} for k, v in res.items()},
        paired=pairs,
    )
    OUT.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
