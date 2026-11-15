"""Figures for the final method (v7), dev-validation sets. fig7: methods on both simulators; fig8: v7 ablation;
fig9: short-query cells vs the genome-wide likelihood-ratio bound."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from probalign.evaluate import wilson_ci
from common import RES, FIG
from loop_common import qset
from make_figures import C, INK, MUTED, SURF  # same palette and rcParams

L = RES / "loop"
def sens(name, s):
    return np.load(L / f"{name}__{s}.npz")["sens"]
def dot(ax, y, v, color, label=None):
    m = v.mean()
    lo, hi = wilson_ci(v.sum(), len(v))
    ax.errorbar([m], [y], xerr=[[m - lo], [hi - m]], fmt="none", ecolor=MUTED, elinewidth=1.4, capsize=3)
    ax.scatter([m], [y], s=55, color=color, zorder=3, edgecolor=SURF, linewidth=1, label=label)
    ax.annotate(f"{m:.3f}", (hi, y), textcoords="offset points", xytext=(6, -3), fontsize=8, color=INK)

def fig7():
    rows_old = [("pBLAST v7 (final)", "v7-fast_[old_sim]"), ("v3 (end of loop)", "v3_glocal+margin"), ("v2 (glocal)", "v2_glocal"), ("v1 (local)", "v1_local"),
                ("same engine, no uncertainty model", "control_ml-k7_ml_local"), ("NCBI blastn, word 7", "BLAST-w7"),
                ("GraphAligner, linear sequence", "GraphAligner_linear_(no_bubbles)"), ("GraphAligner, variation graph", "GraphAligner_tau=0.8")]
    rows_new = [("pBLAST v7 (final)", "v7-fast_[realistic_sim]"), ("v3 (Jukes–Cantor scores)", "v3_glocal+margin"), ("NCBI blastn, word 7", "BLAST-w7")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.6), gridspec_kw={"width_ratios": [1.25, 1]})
    for ax, rows, s, title in ((a, rows_old, "devval", "Uniform-substitution queries (4,800)"), (b, rows_new, "devval2", "Realistic queries (4,800)")):
        for i, (lab, nm) in enumerate(rows):
            dot(ax, len(rows) - 1 - i, sens(nm, s), C[0] if i == 0 else ("#8a897f" if "blastn" in lab or "Graph" in lab else "#5598e7"))
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([r[0] for r in rows][::-1])
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.set_title(title, loc="left")
        ax.set_xlabel("top-1 sensitivity at 1% FPR (95% CI)")
        ax.grid(axis="y", visible=False)
    a.set_xlim(0.45, 1.0)
    b.set_xlim(0.80, 0.97)
    fig.tight_layout()
    fig.savefig(FIG / "fig7_methods_fixed_fpr.png", dpi=200)
    plt.close(fig)

def fig8():
    ab = json.loads((RES / "n11_ablation.json").read_text())
    comps = ["- glocal re-rank (local scores)", "- null adjustment", "- uncertainty model (ML-sequence scores)", "- evolutionary model (Jukes-Cantor)",
             "- short-query seeds (k=7 everywhere)", "- adaptive wildcard"]
    labs = ["query-global re-ranking", "composition-aware null", "uncertainty model", "evolutionary model", "short-query candidates", "adaptive wildcard seeds"]
    fig, ax = plt.subplots(figsize=(6.6, 3.3))
    y = np.arange(len(comps))[::-1]
    h = 0.36
    for j, (tag, s, c, lab) in enumerate((("old sim", "devval", C[0], "uniform-substitution queries"), ("realistic sim", "devval2", C[1], "realistic queries"))):
        vals = [100 * (ab[f"{tag}|{s}|{k}"]["v7"] - ab[f"{tag}|{s}|{k}"]["variant"]) if f"{tag}|{s}|{k}" in ab else np.nan for k in comps]
        ax.barh(y + (0.5 - j) * (h + 0.03), vals, h, color=c, label=lab)
        for yy, v in zip(y + (0.5 - j) * (h + 0.03), vals):
            if not np.isnan(v):
                ax.annotate(f"{v:.1f}", (v, yy), textcoords="offset points", xytext=(4, -3), fontsize=7.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(labs)
    ax.set_xlabel("points of sensitivity at 1% FPR lost when the component is removed")
    ax.set_title("What matters in the final method (validation sets)", loc="left")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0, 4.2)
    fig.tight_layout()
    fig.savefig(FIG / "fig8_ablation_v7.png", dpi=200)
    plt.close(fig)

def fig9():
    b = json.loads((RES / "u1_bound.json").read_text())
    d = qset("devval")
    w0 = d["indel"] == 0
    M = (("genome-wide likelihood-ratio bound", None, "#0b0b0b", "_"), ("pBLAST v7", "v7-fast_[old_sim]", C[0], "o"), ("v3", "v3_glocal+margin", C[1], "s"), ("NCBI blastn, word 7", "BLAST-w7", C[3], "D"))
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
    mus = (0.0, 0.05, 0.1, 0.2)
    for ax, Lq in zip(axes, (30, 50)):
        for lab, nm, c, mk in M:
            ys = [b[f"{Lq},{u}"]["genome_wide"] if nm is None else sens(nm, "devval")[w0 & (d["length"] == Lq) & (d["mu"] == u)].mean() for u in mus]
            ax.plot(range(4), ys, color=c, marker=mk if nm else None, ls="--" if nm is None else "-", lw=1.4 if nm is None else 2, label=lab, markeredgecolor=SURF)
        ax.set_xticks(range(4))
        ax.set_xticklabels([f"{u:g}" for u in mus])
        ax.set_title(f"{Lq} bp, no indels", loc="left")
        ax.set_xlabel("substitution rate μ")
    axes[0].set_ylabel("sensitivity at 1% FPR")
    hh, ll = axes[0].get_legend_handles_labels()
    fig.legend(hh, ll, loc="lower center", ncol=4, fontsize=7.5)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(FIG / "fig9_bound.png", dpi=200)
    plt.close(fig)

fig7()
fig8()
fig9()
print("ok")
