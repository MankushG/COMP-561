"""Generate additional publication-grade figures (vector PDF + 240-DPI PNG):
  1. fig_pipeline: architectural schematic of the v9 probabilistic aligner.
  2. fig_real_human: 3-panel real human chr22 validation (R1 confidence strata, R2 primate-insertion chimeras, R3 empirical calibration & 3x indel enrichment).
  3. fig_bound_and_stages (optional once x12+x17 finish): composition-conditioned indel LR upper bound & stage-by-stage runtime breakdown.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from common import ROOT, RES, FIG

OUT = ROOT / "report" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8.5,
    "axes.titlesize": 9.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.6,
    "legend.frameon": False,
})

C_V9 = "#1b5e91"
C_V7 = "#4a90c2"
C_LOC = "#2a9d8f"
C_CTRL = "#7f8c8d"
C_BLAST = "#c0392b"
C_ACC = "#e67e22"
C_DARK = "#222222"


def savefig(fig, stem):
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=240, bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.png", dpi=240, bbox_inches="tight")
    plt.close(fig)


def fig_pipeline():
    """Clean horizontal-two-row architectural schematic of the v9 alignment pipeline."""
    fig, ax = plt.subplots(figsize=(10.4, 3.8))
    ax.set_xlim(0, 10.4)
    ax.set_ylim(0, 3.8)
    ax.axis("off")

    def box(x, y, w, h, title, body, fc="#eef5fb", ec=C_V9, lw=1.3, title_col=C_V9):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.12",
                           facecolor=fc, edgecolor=ec, linewidth=lw)
        ax.add_patch(p)
        ax.text(x + w / 2, y + h - 0.22, title, ha="center", va="top",
                fontsize=8.2, fontweight="bold", color=title_col)
        ax.text(x + w / 2, y + h - 0.48, body, ha="center", va="top",
                fontsize=7.0, color=C_DARK, linespacing=1.32)

    def arrow(x1, y1, x2, y2, label="", col="#444444", dy=0.12):
        arr = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>,head_length=5,head_width=3",
                              color=col, linewidth=1.2, mutation_scale=1.0)
        ax.add_patch(arr)
        if label:
            ax.text((x1 + x2) / 2, (y1 + y2) / 2 + dy, label, ha="center", va="center",
                    fontsize=6.6, color="#444444", style="italic")

    # Top row: Offline / Self-Calibration & Index Construction
    ax.text(0.15, 3.62, "Offline / Truth-Free Auto-Calibration (build ~1.0 s, 6.7 MB)",
            fontsize=8.0, fontweight="bold", color="#555555")
    box(0.15, 2.35, 2.25, 1.12, "1. Probabilistic Ancestor",
        "ML sequence G[0..L) +\nposteriors conf[0..L)\n(L = 604 kb, boreoeutherian)",
        fc="#f5f7f9", ec="#667788", title_col="#334455")
    box(2.80, 2.35, 2.40, 1.12, "2. Truth-Free Estimator",
        "High-conf pass -> (κ, CpG)\nUncertain pairs -> burst α̂\n(α̂=0 on indep., 0.67 on sim3)",
        fc="#fef6ec", ec=C_ACC, title_col="#b35c00")
    box(5.60, 2.35, 2.20, 1.12, "3. Marginalized PSSM",
        "Column-exact log-odds S[i,b]\nK2P + CpG + split (S₀, S₁)\nfor 2-state Markov burst DP",
        fc="#eef5fb", ec=C_V9, title_col=C_V9)
    box(8.15, 2.35, 2.10, 1.12, "4. Adaptive Wildcard Index",
        "1 wildcard at lowest-conf site\nm ≤ 70 bp: k=6, g=1 (2.4 MB)\nm > 70 bp: k=7, g=1 (4.3 MB)",
        fc="#eef5fb", ec=C_V9, title_col=C_V9)

    arrow(2.43, 2.91, 2.77, 2.91)
    arrow(5.23, 2.91, 5.57, 2.91)
    arrow(7.83, 2.91, 8.12, 2.91)

    # Bottom row: Per-Query Online Search Pipeline
    ax.text(0.15, 1.94, "Online Query Search (~5–14 ms/query, single thread)",
            fontsize=8.0, fontweight="bold", color="#555555")
    box(0.15, 0.35, 1.75, 1.38, "Query q (both ±)",
        "Length m = 30..200+ bp\nRoute to k=6 (≤70)\nor k=7 (>70) index",
        fc="#f5f7f9", ec="#667788", title_col="#334455")
    box(2.20, 0.35, 2.00, 1.38, "Stage 1: Seed + X-Drop",
        "Exact lookup on (G, g=1)\nUngapped PSSM X-drop\nDiag dedup + score prune\n(prune_frac = 0.3)",
        fc="#eef5fb", ec=C_V9, title_col=C_V9)
    box(4.50, 0.35, 2.00, 1.38, "Stage 2: Banded Gotoh",
        "Local affine-gap DP\nO(W·B) compact band\nwhen m > 2B (0 diffs,\n−26% latency at 200 bp)",
        fc="#eef5fb", ec=C_V9, title_col=C_V9)
    box(6.80, 0.35, 1.85, 1.38, "Stage 3: Glocal DP",
        "Top 10–20 hits rescored\nBayesian soft-clip C(m)\n= 12 + 4 log₂(m/50)\n+ Markov burst (α̂ > 0)",
        fc="#e8f6f3", ec=C_LOC, title_col="#1b7368")
    box(8.92, 0.35, 1.35, 1.38, "Stage 4: Null & Stats",
        "8-bin log(m)-interp\ncomposition null\nPOT E-value &\nMAPQ (ECE 0.3%)",
        fc="#fdf2f2", ec=C_BLAST, title_col=C_BLAST)

    arrow(1.93, 1.04, 2.17, 1.04)
    arrow(4.23, 1.04, 4.47, 1.04)
    arrow(6.53, 1.04, 6.77, 1.04)
    arrow(8.68, 1.04, 8.89, 1.04)

    # Vertical dashed connectors from top offline blocks to online stages (clean small arrowheads)
    def v_arrow(x, y1, y2, col):
        ax.add_patch(FancyArrowPatch((x, y1), (x, y2), arrowstyle="-|>,head_length=4.5,head_width=2.6",
                                     color=col, linewidth=1.0, linestyle="--", mutation_scale=1.0))

    # Index -> Stage 1
    ax.plot([9.20, 9.20, 3.20], [2.30, 2.06, 2.06], ls="--", lw=1.0, color="#667788")
    v_arrow(3.20, 2.06, 1.77, "#667788")
    # PSSM -> Stage 2 & Stage 3
    ax.plot([6.70, 6.70, 5.50], [2.30, 2.15, 2.15], ls="--", lw=1.0, color=C_V9)
    v_arrow(5.50, 2.15, 1.77, C_V9)
    ax.plot([6.70, 7.72], [2.15, 2.15], ls="--", lw=1.0, color=C_LOC)
    v_arrow(7.72, 2.15, 1.77, C_LOC)

    fig.tight_layout()
    savefig(fig, "fig_pipeline")


def fig_real_human():
    """3-panel real-biology validation on hg19 chr22:42–43.1 Mb vs boreoeutherian ancestor."""
    r1 = json.loads((RES / "team" / "diag" / "r1_real_human.json").read_text())
    r2 = json.loads((RES / "team" / "diag" / "r2_real_human_chimera.json").read_text())
    r3 = json.loads((RES / "team" / "diag" / "r3_real_human_empirical.json").read_text())
    x16 = json.loads((RES / "team" / "diag" / "x16_bound_and_r1_strata.json").read_text())

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(11.2, 3.3))

    # Panel A: R1 30-bp real human sensitivity stratified by true-locus ancestral confidence
    strata = ["<0.85", "0.85-0.95", ">=0.95"]
    slabs = [f"<0.85\n(n={x16['r1_conf_strata']['<0.85']['n_30']})",
             f"0.85–0.95\n(n={x16['r1_conf_strata']['0.85-0.95']['n_30']})",
             f"≥0.95\n(n={x16['r1_conf_strata']['>=0.95']['n_30']})"]
    x = np.arange(len(strata))
    w = 0.25
    for j, (key, lab, col) in enumerate([
        ("v9_30bp", "v9 (real-est.)", C_V9),
        ("v9_no_unc_30bp", "v9 − uncertainty", C_LOC),
        ("BLAST_w7_30bp", "BLAST (w=7)", C_BLAST),
    ]):
        vals = [x16["r1_conf_strata"][s][key] for s in strata]
        bars = a.bar(x + (j - 1) * w, vals, w * 0.92, color=col, label=lab)
        for bx, v in zip(bars, vals):
            a.text(bx.get_x() + bx.get_width() / 2, v + 0.014, f"{v:.2f}",
                   ha="center", va="bottom", fontsize=6.6, fontweight="bold" if j == 0 else "normal", color=C_DARK)
    a.set_xticks(x)
    a.set_xticklabels(slabs, fontsize=7.6)
    a.set_ylim(0.35, 1.08)
    a.set_ylabel("30-bp Sensitivity @ 1% FPR")
    a.set_xlabel("Mean ancestral confidence at true human locus")
    a.set_title("A. Real human chr22 (R1, 30 bp)", loc="left")
    a.legend(fontsize=7.1, loc="upper left", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.95)
    a.grid(axis="x", visible=False)

    # Panel B: R2 real human primate-specific insertion junction chimeric queries (n=808)
    cfgs = ["50+50", "40+60", "60+100", "40+100"]
    clabs = ["50+50\n(50% ins)", "40+60\n(60% ins)", "60+100\n(62% ins)", "40+100\n(71% ins)"]
    x2 = np.arange(len(cfgs))
    w2 = 0.19
    for j, (mkey, lab, col) in enumerate([
        ("v9 (Bayesian clip)", "v9 (soft-clip)", C_V9),
        ("v9 - glocal (local)", "v9 local", C_LOC),
        ("BLAST-w7", "BLAST (w=7)", C_BLAST),
        ("v7 (hard glocal)", "v7 (glocal)", C_V7),
    ]):
        vals = [r2["methods"][mkey]["by_cfg"][k] for k in cfgs]
        b.bar(x2 + (j - 1.5) * w2, vals, w2 * 0.92, color=col, label=lab)
    b.set_xticks(x2)
    b.set_xticklabels(clabs, fontsize=7.4)
    b.set_ylim(0.0, 0.80)
    b.set_ylabel("Sensitivity @ 1% FPR")
    b.set_xlabel("Conserved core + primate insertion (bp)")
    b.set_title("B. Real insertion junctions (R2, n=808)", loc="left")
    b.legend(fontsize=7.0, loc="upper right", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.95)
    b.grid(axis="x", visible=False)

    # Panel C: R3 empirical calibration & 3x indel enrichment across 440,737 aligned columns
    bins = r3["conf_bins"]
    blabs = [d["bin"] for d in bins]
    x3 = np.arange(len(bins))
    obs_mm = [100 * d["obs_mm"] for d in bins]
    pred_mm = [100 * d["pred_mm"] for d in bins]
    gaps_kb = [d["gap_open_per_kb"] for d in bins]
    l1 = c.plot(x3, obs_mm, "o-", color=C_V9, lw=1.8, markersize=5, label="Obs. mismatch % (left)")
    l2 = c.plot(x3, pred_mm, "s--", color=C_V7, lw=1.3, markersize=4.5, label="Pred. mismatch % (left)")
    c.set_xticks(x3)
    c.set_xticklabels(blabs, fontsize=7.5)
    c.set_xlabel("Boreoeutherian ancestral confidence bin")
    c.set_ylabel("Mismatch rate (%)", color=C_V9)
    c.set_ylim(0, 56)
    c2 = c.twinx()
    c2.spines["top"].set_visible(False)
    l3 = c2.bar(x3, gaps_kb, width=0.45, alpha=0.32, color=C_ACC, label="Gap opens / kb (right)")
    for xi, g in zip(x3, gaps_kb):
        dy = -2.2 if xi == 0 else 0.7
        va = "top" if xi == 0 else "bottom"
        c2.text(xi, g + dy, f"{g:.1f}", ha="center", va=va, fontsize=6.9, color="#8f4500", fontweight="bold")
    c2.set_ylabel("Empirical gap opens / kb", color=C_ACC)
    c2.set_ylim(0, 35)
    c2.grid(False)
    c.set_title("C. Calibration & 3× indel enrichment (R3)", loc="left")
    lines = l1 + l2 + [l3]
    c.legend(lines, [l.get_label() for l in lines], fontsize=6.7, loc="upper right",
             frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.92)

    fig.tight_layout(w_pad=1.2)
    savefig(fig, "fig_real_human")


def fig_bounds_and_calibration():
    """3-panel deep-dive: (A) composition-conditioned indel LR upper bound,
    (B) calibrated MAPQ reliability diagram & POT E-values, (C) v9 stage-by-stage runtime breakdown."""
    x16 = json.loads((RES / "team" / "diag" / "x16_bound_and_r1_strata.json").read_text())
    x13 = json.loads((RES / "team" / "diag" / "x13_calibrated_stats.json").read_text())
    x17 = json.loads((RES / "team" / "diag" / "x17_stage_profiling.json").read_text())

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(11.2, 3.3))

    # Panel A: 30-bp indel=0.02 sensitivity vs composition-conditioned & unconditioned genome-wide LR bounds (orig & sim3)
    mus = [0.0, 0.05, 0.1, 0.2]
    xs = np.arange(len(mus))
    for fname, ls, mk_v, col_v, col_b, lab_p in [
        ("orig", "-", "o", C_V9, C_DARK, "orig"),
        ("sim3", "--", "^", C_ACC, "#775533", "sim3"),
    ]:
        cells = { (r["L"], r["mu"], r["indel"]): r for r in x16["bound_comparison"][f"{fname}_cells"] }
        y_adj = [cells[(30, m, 0.02)]["bound_comp_adj"] for m in mus]
        y_v9 = [cells[(30, m, 0.02)]["v9"] for m in mus]
        a.plot(xs, y_adj, ls, color=col_b, lw=1.3, alpha=0.85, label=f"{lab_p} comp-adj oracle")
        a.plot(xs, y_v9, ls, marker=mk_v, color=col_v, lw=1.8, markersize=5, label=f"{lab_p} v9 (indel=0.02)")
    cells_o = { (r["L"], r["mu"], r["indel"]): r for r in x16["bound_comparison"]["orig_cells"] }
    y_unadj = [cells_o[(30, m, 0.02)]["bound_unadj"] for m in mus]
    a.plot(xs, y_unadj, ":", color=C_CTRL, lw=1.5, label="orig unadj oracle")
    a.set_xticks(xs)
    a.set_xticklabels([f"{m:g}" for m in mus])
    a.set_xlabel(r"Substitution rate $\mu$ (30 bp, indel = 0.02)")
    a.set_ylabel("Sensitivity @ 1% FPR")
    a.set_ylim(0.28, 1.04)
    a.set_title("A. Indel sensitivity vs. LR oracle (X12)", loc="left")
    a.legend(fontsize=6.6, loc="lower left", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.92)

    # Panel B: MAPQ reliability diagram (devval) + POT E-value callout
    b.plot([0, 1], [0, 1], "--", color="#888888", lw=1.0, label="Perfect calibration")
    for key, lab, col, mk in [
        ("logistic_score_margin", f"v9 logistic MAPQ (ECE={x13['posterior_devval']['logistic_score_margin']['ece']:.4f})", C_V9, "o"),
        ("analytic_v9_evalue", f"Analytic E-value (ECE={x13['posterior_devval']['analytic_v9_evalue']['ece']:.4f})", C_ACC, "s"),
    ]:
        bins = x13["posterior_devval"][key]["bins"]
        px = [d["pred"] for d in bins if d["n"] >= 5]
        py = [d["emp"] for d in bins if d["n"] >= 5]
        b.plot(px, py, marker=mk, color=col, lw=1.7, markersize=4.8, label=lab)
    pot = x13["pot_evalue_check"]["nullval"]
    txt = (f"POT E-value (nullval):\n"
           f"E≤0.01: {pot['0.01']['ratio']:.2f}× | E≤0.05: {pot['0.05']['ratio']:.2f}×\n"
           f"E≤0.10: {pot['0.1']['ratio']:.2f}× | E≤0.50: {pot['0.5']['ratio']:.2f}×")
    b.text(0.03, 0.77, txt, transform=b.transAxes, ha="left", va="top", fontsize=6.0,
           bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8f9fa", edgecolor="#cccccc", lw=0.8))
    b.set_xlim(-0.02, 1.03)
    b.set_ylim(-0.02, 1.03)
    b.set_xlabel("Predicted P(top-1 hit is correct)")
    b.set_ylabel("Empirical accuracy (devval)")
    b.set_title("B. Calibrated MAPQ & POT E-values (X13)", loc="left")
    b.legend(fontsize=6.6, loc="upper left", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.92)

    # Panel C: Stage-by-stage single-thread runtime breakdown (orig vs sim3)
    Ls = ["30", "50", "100", "200"]
    labels = ["30\norig", "30\nsim3", "50\norig", "50\nsim3", "100\norig", "100\nsim3", "200\norig", "200\nsim3"]
    x3 = np.arange(len(labels))
    seed_v, sw_v, gl_v = [], [], []
    for L in Ls:
        for fn in ("orig", "sim3"):
            d = x17["stage_breakdown"][fn][L]
            seed_v.append(d["seed_ms"])
            sw_v.append(d["sw_ms"])
            gl_v.append(d["glocal_ms"] + d["null_ms"])
    seed_v, sw_v, gl_v = np.array(seed_v), np.array(sw_v), np.array(gl_v)
    c.bar(x3, seed_v, width=0.68, color=C_V7, label="Seed + X-drop")
    c.bar(x3, sw_v, width=0.68, bottom=seed_v, color=C_V9, label="Banded Gotoh")
    c.bar(x3, gl_v, width=0.68, bottom=seed_v + sw_v, color=C_LOC, label="Glocal / Burst + Null")
    c.set_xticks(x3)
    c.set_xticklabels(labels, fontsize=6.9)
    c.set_ylabel("Single-thread latency (ms / query)")
    c.set_xlabel("Query length (bp) & family")
    c.set_ylim(0, 24.5)
    c.set_title("C. Single-thread stage profiling (X17)", loc="left")
    c.legend(fontsize=6.8, loc="upper left", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.92)
    c.grid(axis="x", visible=False)

    fig.tight_layout(w_pad=1.2)
    savefig(fig, "fig_bounds_and_calibration")


if __name__ == "__main__":
    fig_pipeline()
    fig_real_human()
    if all((RES / "team" / "diag" / f).exists() for f in ("x16_bound_and_r1_strata.json", "x13_calibrated_stats.json", "x17_stage_profiling.json")):
        fig_bounds_and_calibration()
    print("Generated fig_pipeline, fig_real_human, and fig_bounds_and_calibration in report/figures/ and figures/.")
