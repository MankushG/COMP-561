"""Figure: v9 sens@1%FPR by origin-confidence quartile with true, genome-mean and permuted confidences (validation sets)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import ROOT, RES
import make_figures_extra as mfe

OUT = ROOT / "report" / "figures"
FAMS = (("orig", "devval"), ("real", "devval2"), ("sim3", "devval3"), ("chim", "devvalchim"))


def main():
    d = json.loads((RES / "team" / "eval2" / "y2_confctl.json").read_text())["results"]
    fig, axes = plt.subplots(1, 4, figsize=(10.4, 2.7), sharey=True)
    x = np.arange(4)
    for ax, (fn, s) in zip(axes, FAMS):
        r = d[f"{fn}|{s}"]["by_quartile"]
        qs = [f"Q{i + 1}" for i in range(4)]
        true = [r[q]["true"]["sens"] for q in qs]
        mean = [r[q]["mean"]["sens"] for q in qs]
        perm = np.array([[r[q][v]["sens"] for v in ("perm0", "perm1", "perm2")] for q in qs])
        w = 0.26
        ax.bar(x - w, true, w, color=mfe.C_V9, label="true confidences")
        ax.bar(x, mean, w, color=mfe.C_ACC, label="all = genome mean")
        ax.bar(x + w, perm.mean(1), w, color=mfe.C_CTRL, label="permuted (mean of 3 seeds)")
        ax.errorbar(x + w, perm.mean(1), yerr=[perm.mean(1) - perm.min(1), perm.max(1) - perm.mean(1)], fmt="none",
                    ecolor=mfe.C_DARK, lw=0.8, capsize=2)
        e = d[f"{fn}|{s}"]["quartile_edges"]
        ax.set_xticks(x)
        ax.set_xticklabels([f"Q{i + 1}\n{e[i]:.2f}-{e[i + 1]:.2f}" for i in range(4)], fontsize=7)
        ax.set_title(f"{fn} ({s})")
        ax.set_ylim(0.75, 1.0)
        ax.set_xlabel("mean origin confidence quartile")
    axes[0].set_ylabel("top-1 sensitivity @ 1% FPR")
    h, l = axes[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.legend(h, l, loc="upper center", ncol=3, fontsize=7.5)
    fig.savefig(OUT / "fig_y2_conf_controls.pdf", bbox_inches="tight")
    fig.savefig(OUT / "fig_y2_conf_controls.png", dpi=240, bbox_inches="tight")


if __name__ == "__main__":
    main()
