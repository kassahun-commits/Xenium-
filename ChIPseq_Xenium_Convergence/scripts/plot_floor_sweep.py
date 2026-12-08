#!/usr/bin/env python3
"""Robustness figure: median log2FC shift vs the expression floor.

A low-expression artifact would shrink as the floor rises. The neuron effect does
the opposite; the astrocyte effect collapses. That contrast is the main argument
that the neuron result is not driven by unstable low-count log2FC estimates.
"""
import argparse, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convergence_style as S


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stats", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    p.add_argument("--contrast", default="EtOH_MCT1i_vs_EtOH_veh")
    a = p.parse_args()
    S.apply()
    d = pd.read_csv(a.stats)
    d = d[d.contrast == a.contrast]

    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.9), sharex=True)
    styles = {"Neuron": (S.C_NEURON, "o", "-"), "Astrocyte": (S.C_ASTROCYTE, "s", "--")}
    for ax, mark in zip(axes, S.MARK_ORDER):
        ax.axhline(0, color=S.C_ZERO, lw=S.LINEWIDTH, ls=":", zorder=0)
        for ct, (col, mk, ls) in styles.items():
            sub = d[(d.celltype == ct) & (d.mark == mark)].sort_values("basemean_floor")
            if not len(sub):
                continue
            ax.plot(sub.basemean_floor, sub.median_shift, ls, color=col, marker=mk,
                    ms=4, lw=1.2, label=ct)
            for _, r in sub.iterrows():
                sig = "*" if r.perm_p_exprmatched < 0.05 else ""
                ax.annotate(f"{int(r.n_dependent)}{sig}",
                            (r.basemean_floor, r.median_shift),
                            textcoords="offset points", xytext=(0, 7),
                            ha="center", fontsize=S.FONT_SIZE - 2, color=col)
        ax.set_title(mark)
        ax.set_xlabel("baseMean floor")
    axes[0].set_ylabel("median log$_2$FC shift\n(ACSS2-dependent − other)")
    fig.suptitle("Neuron effect strengthens with the expression floor; astrocyte effect collapses\n"
                 "labels = n ACSS2-dependent genes;  * = expression-matched permutation P < 0.05",
                 y=1.06, fontsize=S.FONT_SIZE)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=2, loc="lower center",
               bbox_to_anchor=(0.5, -0.10))
    fig.tight_layout()
    stem = S.stamp("GSE122186xXenium", "FloorSweep", a.contrast, a.date, plot="Line", ext="")[:-1]
    for ext in ("pdf", "png"):
        f = os.path.join(a.outdir, stem + "." + ext); fig.savefig(f); print("wrote", f)
    f = os.path.join(a.outdir, stem + ".csv")
    d[["celltype", "mark", "basemean_floor", "n_dependent", "n_independent",
       "median_shift", "perm_p", "perm_p_exprmatched", "perm_z_exprmatched",
       "MWU_dep_vs_other_p"]].to_csv(f, index=False)
    print("wrote", f)


if __name__ == "__main__":
    main()
