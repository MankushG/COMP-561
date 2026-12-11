"""Figure: top-1 sensitivity vs realised FPR (nullval, nullrev) on the validation sets; band = genomic-block bootstrap 95% CI."""
import csv
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import ROOT, RES
import make_figures_extra as mfe

OUT = ROOT / "report" / "figures"
STY = {"v9": ("v9", mfe.C_V9, "-"), "v7": ("v7", mfe.C_V7, "--"), "control": ("control (ML, k=7)", mfe.C_CTRL, ":"),
       "blast": ("BLAST-w7", mfe.C_BLAST, "-")}
FAMS = (("orig", "devval"), ("real", "devval2"), ("sim3", "devval3"), ("chim", "devvalchim"))


def main():
    rows = defaultdict(list)
    with open(RES / "team" / "eval2" / "y1_fpr_curves.csv") as fh:
        for r in csv.DictReader(fh):
            rows[(r["family"], r["set"], r["method"])].append({k: (float(v) if k not in ("family", "set", "split", "method") else v) for k, v in r.items()})
    fig, axes = plt.subplots(2, 4, figsize=(10.4, 5.0), sharex=True)
    for j, (fn, s) in enumerate(FAMS):
        for i, (ns, lab) in enumerate((("nullval", "shuffled null (nullval)"), ("nullrev", "reversed null (nullrev)"))):
            ax = axes[i, j]
            for m, (name, col, ls) in STY.items():
                R = rows.get((fn, s, m))
                if not R:
                    continue
                x = np.array([r[ns] for r in R])
                y = np.array([r["sens"] for r in R])
                lo = np.array([r["sens_block_lo"] for r in R])
                hi = np.array([r["sens_block_hi"] for r in R])
                ok = x > 0
                ax.plot(x[ok], y[ok], ls, color=col, lw=1.4, label=name)
                ax.fill_between(x[ok], lo[ok], hi[ok], color=col, alpha=0.15, lw=0)
            ax.axvline(0.01, color="#999999", lw=0.7, ls=":")
            ax.set_xscale("log")
            ax.set_xlim(1e-3, 0.1)
            ax.set_xticks([1e-3, 1e-2, 1e-1])
            ax.set_xticklabels(["0.1%", "1%", "10%"])
            if i == 0:
                ax.set_title(f"{fn} ({s})")
            if i == 1:
                ax.set_xlabel("realised FPR")
            if j == 0:
                ax.set_ylabel(f"top-1 sensitivity\n[{lab}]")
    axes[0, 0].legend(loc="lower right", fontsize=7.5)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig_y1_sens_vs_fpr.pdf", bbox_inches="tight")
    fig.savefig(OUT / "fig_y1_sens_vs_fpr.png", dpi=240, bbox_inches="tight")


if __name__ == "__main__":
    main()
