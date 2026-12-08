#!/usr/bin/env python3
"""Figure: Xenium MCT1i effect, split by ACSS2-dependence of the ethanol acetylation gain.

One panel per cell type x histone mark. Within a panel, the Xenium log2FC
distribution for three gene groups:
  ACSS2-dependent    promoter gains H3K*ac after EtOH in WT but not in ACSS2-KD
  ACSS2-independent  gains in both  (internal control: acetate-independent gain)
  other panel genes  everything else on the Xenium panel

Prediction: if MCT1 blockade removes the same acetyl-CoA pool that ACSS2 supplies,
the ACSS2-dependent group should shift DOWN under MCT1i and the independent group
should not.

Writes the figure as PDF + PNG and the plotted values as CSV (MEWS rule 4).
All paths from the command line.
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convergence_style as S

GROUPS = ["ACSS2_dependent", "ACSS2_independent", "other"]
LABELS = {"ACSS2_dependent": "ACSS2-\ndependent",
          "ACSS2_independent": "ACSS2-\nindependent",
          "other": "other panel\ngenes"}
COLORS = {"ACSS2_dependent": S.C_ACSS2_DEP,
          "ACSS2_independent": S.C_ACSS2_INDEP,
          "other": S.C_NOTGAINED}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--genesets", required=True)
    p.add_argument("--stats", required=True)
    p.add_argument("--xenium-de", required=True)
    p.add_argument("--contrast", default="EtOH_MCT1i_vs_EtOH_veh")
    p.add_argument("--floor", type=float, default=50.0)
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    return p.parse_args()


def main():
    a = parse_args()
    S.apply()
    gs = pd.read_csv(a.genesets)
    gs = gs[gs.basemean_floor == a.floor]
    st = pd.read_csv(a.stats)
    st = st[(st.basemean_floor == a.floor) & (st.contrast == a.contrast)]
    de = pd.read_csv(a.xenium_de)
    de = de[de.comparison == a.contrast]

    cts = ["Neuron", "Astrocyte"]
    marks = S.MARK_ORDER
    fig, axes = plt.subplots(len(cts), len(marks), figsize=(5.6, 5.2), sharey=True)
    plotted = []

    for i, ct in enumerate(cts):
        bg = de[(de.celltype == ct) & (de.baseMean >= a.floor)]
        for j, mark in enumerate(marks):
            ax = axes[i, j]
            sub = gs[(gs.celltype == ct) & (gs.mark == mark)]
            named = set(sub.gene)
            data = {
                "ACSS2_dependent": sub.loc[sub.set == "ACSS2_dependent", "xenium_log2FC"].to_numpy(),
                "ACSS2_independent": sub.loc[sub.set == "ACSS2_independent", "xenium_log2FC"].to_numpy(),
                "other": bg.loc[~bg.gene.isin(named), "log2FoldChange"].to_numpy(),
            }
            ax.axhline(0, color=S.C_ZERO, lw=S.LINEWIDTH, ls="--", zorder=0)
            for k, g in enumerate(GROUPS):
                v = data[g]
                if len(v) == 0:
                    continue
                bp = ax.boxplot([v], positions=[k], widths=0.55, showfliers=False,
                                patch_artist=True, medianprops=dict(color="black", lw=1.2),
                                whiskerprops=dict(lw=S.LINEWIDTH),
                                capprops=dict(lw=S.LINEWIDTH),
                                boxprops=dict(lw=S.LINEWIDTH))
                bp["boxes"][0].set_facecolor(COLORS[g]); bp["boxes"][0].set_alpha(0.45)
                if g != "other":
                    x = np.random.default_rng(0).normal(k, 0.07, len(v))
                    ax.scatter(x, v, s=4, color=COLORS[g], alpha=0.75, lw=0, zorder=3)
                plotted += [dict(celltype=ct, mark=mark, group=g, gene=None,
                                 log2FC=float(z)) for z in v]
            r = st[(st.celltype == ct) & (st.mark == mark)]
            if len(r):
                r = r.iloc[0]
                ax.set_title(f"{ct} · {mark}\nn$_{{dep}}$={int(r.n_dependent)}  "
                             f"shift={r.median_shift:+.2f}\n"
                             f"expr-matched P={r.perm_p_exprmatched:.3g}", pad=4)
            ax.set_xticks(range(len(GROUPS)))
            ax.set_xticklabels([LABELS[g] for g in GROUPS])
            if j == 0:
                ax.set_ylabel("Xenium log$_2$FC\nMCT1i vs vehicle (+EtOH)")
    for ax in axes.ravel():
        ax.set_ylim(-3.2, 3.2)
    fig.suptitle("Ethanol acetylation gains that require ACSS2 (Mews 2019, GSE122186)\n"
                 "shift DOWN under MCT1 inhibition in neurons, UP in astrocytes\n"
                 f"baseMean $\\geq$ {a.floor:g}; P = expression-matched label permutation, two-sided",
                 y=1.00, fontsize=S.FONT_SIZE)
    fig.tight_layout()

    stem = S.stamp("GSE122186xXenium", "ConvergenceBox", a.contrast, a.date,
                   plot="BoxStrip", ext="")[:-1]
    for ext in ("pdf", "png"):
        f = os.path.join(a.outdir, stem + "." + ext)
        fig.savefig(f)
        print("wrote", f)
    f_csv = os.path.join(a.outdir, stem + ".csv")
    pd.DataFrame(plotted).to_csv(f_csv, index=False)
    print("wrote", f_csv)


if __name__ == "__main__":
    main()
