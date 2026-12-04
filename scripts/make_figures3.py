"""Generate publication-grade figures (vector PDF + 240-DPI PNG) from heldout4/ and diagnostics D1-D3."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from probalign import genome, qio
from probalign.evaluate import wilson_ci
from common import ROOT, RES, FIG

OUT = ROOT / "report" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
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


def tag(name):
    return name.replace(" ", "_").replace("/", "-")


def fig_h4_main():
    summ = json.loads((RES / "final4" / "summary.json").read_text())
    fams = [("orig", "Original (JC)\n6,400 queries"),
            ("real", "Realistic (K2P+CpG)\n6,400 queries"),
            ("sim3", "Stress-test (sim3)\n6,400 queries"),
            ("chim", "Chimeric (30–50% flank)\n3,200 queries")]
    methods = [
        ("v9 (Bayesian clip + Markov burst + banded)", "v9 (final)", C_V9),
        ("v7", "v7 (glocal)", C_V7),
        ("v3 (JC, glocal + margin)", "v3", "#8cb4d5"),
        ("control (ML sequence, k=7, local)", "Control (ML)", C_CTRL),
        ("NCBI blastn word 7", "BLAST (w=7)", C_BLAST),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(10.5, 2.7), sharey=True)
    for ax, (f, title) in zip(axes, fams):
        ys = np.arange(len(methods))[::-1]
        for y, (mkey, lab, col) in zip(ys, methods):
            d = summ[f"{mkey} | {f}"]
            m, (lo, hi) = d["sens"], d["ci"]
            ax.errorbar([m], [y], xerr=[[m - lo], [hi - m]], fmt="none", ecolor="#555555", elinewidth=1.2, capsize=2.5)
            ax.scatter([m], [y], s=48 if "v9" in lab else 34, color=col, zorder=3,
                       edgecolor="white", linewidth=0.7)
            ax.annotate(f"{m:.3f}", (hi, y), textcoords="offset points", xytext=(4, -3),
                        fontsize=7.5, fontweight="bold" if "v9" in lab else "normal", color=C_DARK)
        ax.set_title(title, loc="left")
        ax.set_xlabel("Sens. @ 1% FPR")
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0.76 if f == "chim" else 0.79, 1.005)
    axes[0].set_yticks(np.arange(len(methods))[::-1])
    axes[0].set_yticklabels([m[1] for m in methods])
    axes[0].set_ylim(-0.6, len(methods) - 0.4)
    fig.tight_layout(w_pad=1.0)
    savefig(fig, "fig_h4_main")


def fig_h4_ablation():
    summ = json.loads((RES / "final4" / "summary.json").read_text())
    final = "v9 (Bayesian clip + Markov burst + banded)"
    comps = [
        ("FINAL - Bayesian soft-clipping (pure glocal)", "Bayesian soft-clipping"),
        ("FINAL - glocal re-rank (local scores)", "Glocal re-ranking"),
        ("FINAL - uncertainty model (ML scores)", "Uncertainty model"),
        ("FINAL - composition-aware null", "Composition-aware null"),
        ("FINAL - evolutionary model (Jukes-Cantor)", "Evolutionary model"),
        ("FINAL - short-query candidates", "Short-query candidates"),
        ("FINAL - Markov burst-error DP (indep. cols)", "Markov burst-error DP"),
        ("FINAL - adaptive wildcard", "Adaptive wildcard seeds"),
    ]
    fams = [("orig", "orig", C_V9), ("real", "real", C_LOC), ("sim3", "sim3", C_ACC), ("chim", "chim", C_BLAST)]
    fig, ax = plt.subplots(figsize=(7.2, 3.7))
    y = np.arange(len(comps))[::-1]
    h = 0.19
    for j, (fk, flab, col) in enumerate(fams):
        vals = []
        for ck, _ in comps:
            key = f"{ck} | {fk}"
            vals.append(100.0 * (summ[f"{final} | {fk}"]["sens"] - summ[key]["sens"]) if key in summ else np.nan)
        offs = (1.5 - j) * h
        ax.barh(y + offs, vals, h * 0.9, color=col, label=flab)
    ax.axvline(0.0, color="#444444", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([c[1] for c in comps])
    ax.set_xlabel("Percentage points of sensitivity @ 1% FPR lost when removed from v9")
    ax.set_title("Leave-one-out ablation of v9 on heldout4", loc="left")
    ax.legend(ncol=4, loc="lower right", fontsize=8)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(-0.5, 8.2)
    fig.tight_layout()
    savefig(fig, "fig_h4_ablation")


def fig_h4_conf_and_cells():
    _, conf = genome.load_genome()
    final = "v9 (Bayesian clip + Markov burst + banded)"
    f_dir = RES / "final4"
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.3))

    # Panel A: accuracy by ancestral-confidence quartile on heldout4/sim3
    qs3 = qio.load_queryset(ROOT / "heldout4" / "sim3.npz")
    mean_c = np.array([conf[int(s):int(e)].mean() for s, e in zip(qs3["start"], qs3["end"])])
    edges = np.quantile(mean_c, [0.0, 0.25, 0.5, 0.75, 1.0])
    q_idx = np.clip(np.digitize(mean_c, edges[1:-1]), 0, 3)
    qlabs = [f"Q{k+1}\n({edges[k]:.2f}–{edges[k+1]:.2f})" for k in range(4)]
    for mkey, lab, col, mk in (
        (final, "v9 (final)", C_V9, "o"),
        ("FINAL - uncertainty model (ML scores)", "v9 − uncertainty", C_LOC, "s"),
        ("NCBI blastn word 7", "BLAST (w=7)", C_BLAST, "D"),
    ):
        s = np.load(f_dir / f"{tag(mkey)}__sim3.npz")["sens"]
        ys = [s[q_idx == k].mean() for k in range(4)]
        a.plot(range(4), ys, marker=mk, color=col, lw=1.8, markersize=5.5, label=lab)
    a.set_xticks(range(4))
    a.set_xticklabels(qlabs, fontsize=7.5)
    a.set_ylabel("Sensitivity @ 1% FPR")
    a.set_xlabel("Origin mean ancestral confidence quartile (heldout4/sim3)")
    a.set_title("A. Gain concentrates where genome is uncertain", loc="left")
    a.legend(fontsize=7.8, loc="lower right")
    a.set_ylim(0.70, 0.99)

    # Panel B: chimeric cells (hom x flank) on heldout4/chim
    z_v9 = np.load(f_dir / f"{tag(final)}__chim.npz")
    z_v7 = np.load(f_dir / f"{tag('v7')}__chim.npz")
    z_loc = np.load(f_dir / f"{tag('FINAL - glocal re-rank (local scores)')}__chim.npz")
    z_bl = np.load(f_dir / f"{tag('NCBI blastn word 7')}__chim.npz")
    cells = [(35, 0.5, "35 bp\n50% flank"), (35, 0.3, "35 bp\n30% flank"),
             (70, 0.5, "70 bp\n50% flank"), (70, 0.3, "70 bp\n30% flank")]
    x = np.arange(len(cells))
    w = 0.19
    for j, (z, lab, col) in enumerate((
        (z_v9, "v9 (final)", C_V9),
        (z_loc, "v9 local", C_LOC),
        (z_bl, "BLAST (w=7)", C_BLAST),
        (z_v7, "v7 (glocal)", C_V7),
    )):
        vals = [z["sens"][(z["hom"] == h) & (np.isclose(z["flank"], fl))].mean() for h, fl, _ in cells]
        b.bar(x + (j - 1.5) * w, vals, w * 0.92, color=col, label=lab)
    b.set_xticks(x)
    b.set_xticklabels([c[2] for c in cells], fontsize=7.8)
    b.set_ylabel("Sensitivity @ 1% FPR")
    b.set_title("B. Chimeric queries by core length & flank (heldout4)", loc="left")
    b.legend(fontsize=7.3, loc="lower right", frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.95)
    b.set_ylim(0.60, 1.03)
    b.grid(axis="x", visible=False)

    fig.tight_layout()
    savefig(fig, "fig_h4_conf_and_cells")


def fig_burst_and_robust():
    d1 = json.loads((RES / "team" / "diag" / "d1_burst_curve.json").read_text())
    d2 = json.loads((RES / "team" / "diag" / "d2_robustness_v9.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.2))

    # Panel A: rho -> alpha_hat & 30-bp sensitivity gain
    rhos = sorted(float(k) for k in d1)
    alphas = [d1[str(r)]["alpha_hat"] for r in rhos]
    gain30 = [100.0 * (d1[str(r)]["burst_30"] - d1[str(r)]["indep_30"]) for r in rhos]
    l1 = a.plot(rhos, alphas, "o-", color=C_V9, lw=1.8, label=r"Estimated $\hat{\alpha}(\rho)$ (left)")
    a.set_xlabel(r"True AR(1) copula error correlation $\rho$")
    a.set_ylabel(r"Truth-free estimated $\hat{\alpha}$", color=C_V9)
    a.set_ylim(-0.05, 1.0)
    a2 = a.twinx()
    a2.spines["top"].set_visible(False)
    l2 = a2.bar(rhos, gain30, width=0.08, alpha=0.35, color=C_ACC, label="30-bp sens. gain, pts (right)")
    a2.set_ylabel("30-bp gain over indep. (pts)", color=C_ACC)
    a2.grid(False)
    a.set_title("A. Self-estimated Markov burst tracking", loc="left")
    lines = l1 + [l2]
    a.legend(lines, [l.get_label() for l in lines], fontsize=7.5, loc="upper left")

    # Panel B: extreme flank stress test
    flanks = sorted(float(k) for k in d2["flank"])
    pct = [int(round(100 * f)) for f in flanks]
    for mkey, lab, col, mk in (
        ("v9", "v9 (final)", C_V9, "o"),
        ("v7", "v7 (glocal)", C_V7, "s"),
        ("control", "Control (ML)", C_CTRL, "^"),
        ("BLAST-w7", "BLAST (w=7)", C_BLAST, "D"),
    ):
        ys = [d2["flank"][str(f)][mkey]["sens"] for f in flanks]
        b.plot(pct, ys, marker=mk, color=col, lw=1.8, markersize=5, label=lab)
    b.set_xlabel("Random non-homologous flank (% of query; 35-bp core)")
    b.set_ylabel("Sensitivity @ 1% FPR")
    b.set_title("B. Stress test under extreme chimeric flanks", loc="left")
    b.legend(fontsize=7.5, loc="lower left")
    b.set_ylim(0.15, 1.02)

    fig.tight_layout()
    savefig(fig, "fig_burst_and_robust")


def fig_bound_and_timing():
    bnd = json.loads((RES / "u1_bound.json").read_text())
    d3 = json.loads((RES / "team" / "diag" / "d3_timing_mem.json").read_text())
    f_dir = RES / "final4"
    final = "v9 (Bayesian clip + Markov burst + banded)"
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.2))

    # Panel A: 30-bp indel-free heldout4/orig vs the U1 ungapped LR reference. Not an upper bound for v9: v9 exceeds it
    # at mu >= 0.05 (per-query composition null vs U1's single threshold from 300 nulls; different query sets). See A1.
    mus = (0.0, 0.05, 0.1, 0.2)
    z_v9 = np.load(f_dir / f"{tag(final)}__orig.npz")
    z_v3 = np.load(f_dir / f"{tag('v3 (JC, glocal + margin)')}__orig.npz")
    z_bl = np.load(f_dir / f"{tag('NCBI blastn word 7')}__orig.npz")
    a.plot(range(4), [bnd[f"30,{u}"]["genome_wide"] for u in mus], "--", color=C_DARK, lw=1.5, label="Ungapped LR reference (U1, dev-region queries)")
    for z, lab, col, mk in ((z_v9, "v9 (final)", C_V9, "o"), (z_v3, "v3", C_V7, "s"), (z_bl, "BLAST (w=7)", C_BLAST, "D")):
        ys = [z["sens"][(z["length"] == 30) & (z["indel"] == 0) & np.isclose(z["mu"], u)].mean() for u in mus]
        a.plot(range(4), ys, marker=mk, color=col, lw=1.8, markersize=5, label=lab)
    a.set_xticks(range(4))
    a.set_xticklabels([f"{u:g}" for u in mus])
    a.set_xlabel(r"Substitution rate $\mu$ (30 bp, indel-free, heldout4/orig)")
    a.set_ylabel("Sensitivity @ 1% FPR")
    a.set_title("A. Short-query sensitivity vs. LR reference", loc="left")
    a.legend(fontsize=7.5, loc="lower left")

    # Panel B: single-thread runtime vs query length (log scale so both BLAST regimes and v9 vs v7 are clear)
    Ls = [30, 50, 70, 100, 140, 200]
    for mkey, lab, col, mk in (
        ("v9", "v9 (banded)", C_V9, "o"),
        ("v9 (Markov burst, sim3)", "v9 (Markov burst)", C_ACC, "^"),
        ("v7", "v7-fast", C_V7, "s"),
        ("BLAST-w7 (1 thread)", "BLAST w=7 (E≤1000)", C_BLAST, "D"),
    ):
        ys = [d3["ms_per_query"][mkey][str(L)] for L in Ls]
        b.plot(Ls, ys, marker=mk, color=col, lw=1.8, markersize=5, label=lab)
    b.plot([30, 50, 100, 200], [2.2, 2.6, 3.7, 6.0], "D--", color=C_BLAST, lw=1.2, markersize=4, alpha=0.75, label="BLAST w=7 (E≤10, E8)")
    b.set_yscale("log")
    b.set_yticks([2, 5, 10, 20, 50, 150])
    b.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    b.set_ylim(1.8, 220)
    b.set_xlabel("Query length (bp)")
    b.set_ylabel("Single-thread latency (ms / query, log)")
    b.set_title("B. Single-thread runtime scaling", loc="left")
    b.legend(fontsize=6.9, loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor="#dddddd", framealpha=0.92)

    fig.tight_layout()
    savefig(fig, "fig_bound_and_timing")


if __name__ == "__main__":
    fig_h4_main()
    fig_h4_ablation()
    fig_h4_conf_and_cells()
    if (RES / "team" / "diag" / "d1_burst_curve.json").exists() and (RES / "team" / "diag" / "d2_robustness_v9.json").exists():
        fig_burst_and_robust()
    if (RES / "team" / "diag" / "d3_timing_mem.json").exists():
        fig_bound_and_timing()
    print("All figures generated in report/figures/ and figures/.")
