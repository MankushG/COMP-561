"""Figures for the report. fig1 (seeding), fig4 (calibration), fig5 (timing) use dev results;
fig2/fig3 use the held-out results in results/final/ (skipped until they exist)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from probalign import simulate
from common import RES, FIG, ROOT, load

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]  # fixed categorical order
INK, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#e6e5e1", "#fcfcfb"
MK = ["o", "s", "^", "D"]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF, "legend.frameon": False,
                     "lines.linewidth": 2, "lines.markersize": 5.5, "axes.titlesize": 9.5, "axes.titleweight": "bold"})
FIG.mkdir(exist_ok=True)

def fig1():
    e3 = {r["name"]: r for r in json.loads((RES / "e3_seeding.json").read_text())}
    e3c = {r["name"]: r for r in json.loads((RES / "e3c_families.json").read_text())}
    allr = {**e3, **e3c}
    series = [("ML word, contiguous k-mer (k = 7…12)", [f"ml k={k}" for k in (7, 8, 9, 10, 11, 12)]),
              ("+ alternative words, k = 11 (τ = 0.1…0.005)", ["ml k=11"] + [f"words k=11 tau={t}" for t in (0.1, 0.05, 0.02, 0.005)]),
              ("adaptive wildcards, g = 2 (k = 7…13)", [f"adaptive k={k} g=2" for k in (7, 8, 9, 10, 11, 12, 13)]),
              ("best of 8 spaced shapes (w = 9, 11, 12)", [f"spaced-family w={w} F=8" for w in (9, 11, 12)])]
    fig, ax = plt.subplots(figsize=(6.4, 3.9))
    for (lab, names), c, m in zip(series, C, MK):
        pts = sorted((allr[n]["random_hits_per_100mer"], allr[n]["recall"]) for n in names)
        ax.plot(*zip(*pts), color=c, marker=m, label=lab, markeredgecolor=SURF, markeredgewidth=0.8)
    for n, t, dy in (("ml k=7", "k=7", -0.013), ("ml k=11", "k=11", -0.014), ("ml k=12", "k=12", -0.014), ("spaced-family w=9 F=8", "w=9", 0.007),
                     ("spaced-family w=12 F=8", "w=12", 0.007)):
        ax.annotate(t, (allr[n]["random_hits_per_100mer"], allr[n]["recall"] + dy), ha="center", color=MUTED, fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("chance seed hits per 100-bp query (both strands) — cost")
    ax.set_ylabel("seed recall (true locus seeded)")
    ax.set_title("Seed sensitivity vs. cost (1,920 dev queries)", loc="left")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_seeding_tradeoff.png", dpi=200)
    plt.close(fig)

def fig4():
    e5 = json.loads((RES / "e5_calibration_marginal_mu0.1.json").read_text())
    e6 = json.loads((RES / "e6_robustness.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.5))
    es = np.logspace(-2.3, 0.7, 40)
    a.plot(1 - np.exp(-es), 1 - np.exp(-es), color=MUTED, lw=1, ls="--", label="perfect calibration")
    for (name, lab), c, m in zip((("uniform", "uniform random"), ("shuffled-genomic", "shuffled genomic"), ("reversed-genomic", "reversed genomic")), C, MK):
        lam, K, beta, n = e5["lam"], e5["K"], e5["beta"], 2 * 604466
        E = np.concatenate([K * max(int(mm) - beta, 1) * n * np.exp(-lam * np.array(v["maxima"])) for mm, v in e5[name].items()])
        a.plot(1 - np.exp(-es), [(E <= e).mean() for e in es], color=c, label=lab)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("expected P(best null hit has E ≤ e)")
    a.set_ylabel("observed fraction of null queries")
    a.set_title("E-value calibration by null model", loc="left")
    a.legend(fontsize=8, loc="upper left")
    cal = np.array(e6["posterior_calibration"])
    b.plot([0, 1], [0, 1], color=MUTED, lw=1, ls="--")
    b.plot(cal[:, 3], cal[:, 4], color=C[0], marker="o", markeredgecolor=SURF)
    for x, y, nn in zip(cal[:, 3], cal[:, 4], cal[:, 2]):
        if x < 0.9:
            b.annotate(f"n={int(nn)}", (x, y), textcoords="offset points", xytext=(6, -9), fontsize=7, color=MUTED)
    b.annotate(f"posterior ≥ 0.9: n={int(cal[cal[:, 3] >= 0.9, 2].sum())}", (1.0, 1.0), textcoords="offset points", xytext=(-4, -16), ha="right", fontsize=7, color=MUTED)
    b.set_xlabel("mean reported posterior of top hit")
    b.set_ylabel("fraction of top hits correct")
    b.set_title("Mapping-posterior reliability (dev)", loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "fig4_calibration.png", dpi=200)
    plt.close(fig)

def fig5():
    t = json.loads((RES / "e8_timing.json").read_text())["ms_per_query"]
    Ls = sorted(int(k) for k in t)
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    for (k, lab), c, m in zip((("adapt-k7 / marginal", "pBLAST-sensitive"), ("fam-w9 / marginal", "pBLAST-fast"), ("BLAST blastn-w7", "NCBI blastn, word 7"), ("exhaustive oracle", "exhaustive DP (oracle)")), C, MK):
        ys = [t[str(L)][k] for L in Ls]
        ax.plot(Ls, ys, color=c, marker=m, markeredgecolor=SURF, label=lab)
    ax.set_yscale("log")
    ax.set_ylim(0.5, 2e4)
    ax.legend(fontsize=8, ncol=2, loc="upper left")
    ax.set_xticks(Ls)
    ax.set_xlabel("query length (bp)")
    ax.set_ylabel("ms per query (single thread)")
    ax.set_title("Running time (600 kb genome; ±2× run-to-run)", loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "fig5_timing.png", dpi=200)
    plt.close(fig)

def fig23():
    """Held-out-2 accuracy of the final design (v2) by cell and by genome confidence, and the ablation."""
    F = RES / "final2"
    if not (F / "oracle_exhaustive_marginal_local.npz").exists():
        print("held-out-2 results not complete: skipping fig2/fig3/fig6")
        return
    qs = simulate.load_queryset(ROOT / "heldout2" / "test.npz")
    seq, conf = load()
    M = (("v2_pBLAST-map", "pBLAST-map (v2: glocal re-rank)"), ("v1_pBLAST-sensitive", "pBLAST v1 (local)"),
         ("control_ml-k7_ml_scoring_local", "same engine, no uncertainty model"), ("BLAST_blastn-w7", "NCBI blastn, word 7"))
    top = {k: np.load(F / f"{k}.npz")["top1"] for k, _ in M}
    fig, axes = plt.subplots(1, 4, figsize=(9.2, 2.9), sharey=True)
    mus = np.unique(qs["mu"])
    for ax, L in zip(axes, np.unique(qs["length"])):
        for (k, lab), c, m in zip(M, C, MK):
            ax.plot(range(len(mus)), [top[k][(qs["length"] == L) & (qs["mu"] == u)].mean() for u in mus], color=c, marker=m, label=lab, markeredgecolor=SURF)
        ax.set_xticks(range(len(mus)))
        ax.set_xticklabels([f"{u:g}" for u in mus])
        ax.set_title(f"{int(L)} bp", loc="left")
        ax.set_xlabel("substitution rate μ")
    axes[0].set_ylabel("top-1 accuracy (held-out)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    fig.savefig(FIG / "fig2_heldout_accuracy.png", dpi=200)
    plt.close(fig)
    mc = np.array([conf[s:e].mean() for s, e in zip(qs["start"], qs["end"])])
    qq = np.quantile(mc, [0, .25, .5, .75, 1])
    fig, ax = plt.subplots(figsize=(6.6, 3.5))
    wd = 0.19
    for j, ((k, lab), c) in enumerate(zip(M, C)):
        ys = [top[k][(mc >= qq[i]) & ((mc < qq[i + 1]) | (i == 3))].mean() for i in range(4)]
        xs = np.arange(4) + (j - 1.5) * (wd + 0.015)
        ax.bar(xs, ys, wd, color=c, label=lab)
        for x, y in zip(xs, ys):
            ax.annotate(f"{y:.3f}"[1:], (x, y), ha="center", va="bottom", fontsize=6.5, color=MUTED)
    lo = min(top[k][(mc < qq[1])].mean() for k, _ in M)
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"{qq[i]:.2f}–{qq[i+1]:.2f}" for i in range(4)])
    ax.set_ylim(max(0.5, lo - 0.05), 1.03)
    ax.set_xlabel("mean confidence of the query's true origin (quartiles)")
    ax.set_ylabel("top-1 accuracy (held-out)")
    ax.set_title("Where the gain is: accuracy by genome confidence", loc="left")
    ax.legend(fontsize=7.5, ncol=2, loc="upper left")
    ax.grid(axis="x", visible=False)
    fig.tight_layout()
    fig.savefig(FIG / "fig3_heldout_by_confidence.png", dpi=200)
    plt.close(fig)
    # ablation: one hue, value-labelled horizontal bars with Wilson CIs
    from probalign.evaluate import wilson_ci
    A = (("v2_pBLAST-map", "full design (v2)"), ("v1_pBLAST-sensitive", "− glocal re-ranking"), ("v2_without_marginal_scores", "− marginal scores"),
         ("v2_without_adaptive_wildcard", "− adaptive wildcard seeds"), ("control_ml-k7_ml_scoring_local", "− all three"), ("BLAST_blastn-w7", "NCBI blastn, word 7"))
    vals = [np.load(F / f"{k}.npz")["top1"] for k, _ in A]
    fig, ax = plt.subplots(figsize=(6.2, 2.9))
    y = np.arange(len(A))[::-1]
    mean = [v.mean() for v in vals]
    ci = [wilson_ci(v.sum(), len(v)) for v in vals]
    ax.errorbar(mean, y, xerr=[[m - c[0] for m, c in zip(mean, ci)], [c[1] - m for m, c in zip(mean, ci)]], fmt="none", ecolor=MUTED, elinewidth=1.5, capsize=3)
    ax.scatter(mean, y, s=60, color=[C[0]] + ["#5598e7"] * 4 + ["#8a897f"], zorder=3, edgecolor=SURF, linewidth=1)
    for yy, m_, c_ in zip(y, mean, ci):
        ax.annotate(f"{m_:.3f}", (c_[1], yy), textcoords="offset points", xytext=(7, -3), fontsize=8, color=INK)
    ax.set_yticks(y)
    ax.set_ylim(-0.6, len(A) - 0.4)
    ax.set_yticklabels([lab for _, lab in A])
    ax.set_xlim(min(mean) - 0.02, max(mean) + 0.012)
    ax.set_xlabel("top-1 accuracy (held-out, 12,800 queries; 95% CI)")
    ax.set_title("Ablation: remove one component at a time", loc="left")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    fig.savefig(FIG / "fig6_ablation.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    fig4()
    fig5()
    fig23()
    print("figures written")
