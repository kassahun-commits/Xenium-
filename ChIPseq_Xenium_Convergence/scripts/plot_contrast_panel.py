#!/usr/bin/env python3
"""Median log2FC shift of the ACSS2-dependent gene set across Xenium contrasts.

Runs the convergence statistic for every contrast in the Xenium pseudobulk table and
plots the median shift (ACSS2-dependent minus other panel genes) with a bootstrap CI.

The point of the panel is the PATTERN across the three ethanol-related contrasts:
  EtOH_veh_vs_H2O_veh      alcohol alone        -> expect UP if the set is alcohol-responsive
  EtOH_MCT1i_vs_EtOH_veh   alcohol + MCT1i      -> expect DOWN if MCT1 supplies the acetate
  H2O_MCT1i_vs_H2O_veh     MCT1i alone          -> expect FLAT (no alcohol, no acetate load)

MCT1i alone is the specificity control: MCT1 blockade with no alcohol on board should
not move an acetate-dependent gene set.
"""
import argparse, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convergence_style as S

RNG = np.random.default_rng(7)
# Only the alcohol-axis contrasts. The MAT2A OE/KD arms received no alcohol, so
# they are a separate experiment, not a specificity control for this question.
ORDER = ["EtOH_veh_vs_H2O_veh", "EtOH_MCT1i_vs_EtOH_veh", "H2O_MCT1i_vs_H2O_veh"]
NICE = {"EtOH_veh_vs_H2O_veh": "EtOH\nvs H$_2$O",
        "EtOH_MCT1i_vs_EtOH_veh": "EtOH+MCT1i\nvs EtOH",
        "H2O_MCT1i_vs_H2O_veh": "MCT1i alone\nvs H$_2$O"}


def sets_for(acet, mark, mode, index):
    c = lambda g, t: acet[f"{mark}_{g}_{t}_{mode}"].reindex(index).fillna(False).astype(bool)
    gw = c("WT", "EtOH") & ~c("WT", "Untreated")
    gk = c("KD", "EtOH") & ~c("KD", "Untreated")
    return gw & ~gk


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--acetyl-matrix", required=True)
    p.add_argument("--xenium-de", required=True)
    p.add_argument("--mode", default="dm")
    p.add_argument("--floor", type=float, default=50.0)
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    a = p.parse_args()
    S.apply()
    acet = pd.read_csv(a.acetyl_matrix).set_index("gene")
    de_all = pd.read_csv(a.xenium_de)

    rows = []
    for ct in ["Neuron", "Astrocyte"]:
        for mark in S.MARK_ORDER:
            for con in ORDER:
                de = de_all[(de_all.comparison == con) & (de_all.celltype == ct)].set_index("gene")
                idx = acet.index.intersection(de.index)
                sub = de.loc[idx]; sub = sub[sub.baseMean >= a.floor]
                dep = sets_for(acet, mark, a.mode, sub.index)
                if dep.sum() < 10:
                    continue
                v, lab = sub.log2FoldChange.to_numpy(), dep.to_numpy()
                obs = np.median(v[lab]) - np.median(v[~lab])
                boot = np.array([np.median(RNG.choice(v[lab], lab.sum())) -
                                 np.median(RNG.choice(v[~lab], (~lab).sum()))
                                 for _ in range(2000)])
                dec = pd.qcut(sub.baseMean.rank(method="first"), 10, labels=False).to_numpy()
                want = pd.Series(dec[lab]).value_counts()
                pool = {d: np.flatnonzero((dec == d) & ~lab) for d in want.index}
                null = np.array([(lambda m: np.median(v[m]) - np.median(v[~m]))(
                    np.isin(np.arange(len(v)),
                            np.concatenate([RNG.choice(pool[d], c, replace=False)
                                            for d, c in want.items()])))
                    for _ in range(5000)])
                pval = ((np.abs(null - null.mean()) >= abs(obs - null.mean())).sum() + 1) / 5001
                rows.append(dict(celltype=ct, mark=mark, contrast=con, n_dep=int(lab.sum()),
                                 shift=float(obs), ci_lo=float(np.percentile(boot, 2.5)),
                                 ci_hi=float(np.percentile(boot, 97.5)),
                                 perm_p_exprmatched=float(pval),
                                 MWU_p=float(stats.mannwhitneyu(v[lab], v[~lab]).pvalue)))
    d = pd.DataFrame(rows)

    fig, axes = plt.subplots(1, 2, figsize=(6.2, 3.4), sharey=True)
    for ax, mark in zip(axes, S.MARK_ORDER):
        ax.axhline(0, color=S.C_ZERO, lw=S.LINEWIDTH, ls=":")
        for off, (ct, col) in enumerate([("Neuron", S.C_NEURON), ("Astrocyte", S.C_ASTROCYTE)]):
            sub = d[(d.mark == mark) & (d.celltype == ct)].set_index("contrast").reindex(ORDER).dropna(subset=["shift"])
            x = np.arange(len(ORDER)) + (off - 0.5) * 0.26
            keep = [i for i, c in enumerate(ORDER) if c in sub.index]
            s = sub.loc[[ORDER[i] for i in keep]]
            ax.errorbar(x[keep], s["shift"].to_numpy(),
                        yerr=[s["shift"] - s.ci_lo, s.ci_hi - s["shift"]],
                        fmt="o", ms=5, color=col, lw=1.1, capsize=2.5, label=ct)
            for xi, (_, r) in zip(x[keep], s.iterrows()):
                if r.perm_p_exprmatched < 0.05:
                    ax.annotate("*", (xi, r.ci_hi + 0.03), ha="center", color=col,
                                fontsize=S.FONT_SIZE + 2)
        ax.set_xticks(range(len(ORDER)))
        ax.set_xticklabels([NICE[c] for c in ORDER])
        ax.set_title(mark)
    axes[0].set_ylabel("median log$_2$FC shift\n(ACSS2-dependent − other panel genes)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.12))
    fig.suptitle("ACSS2-dependent set: UP with alcohol, DOWN when MCT1 is blocked, flat without alcohol\n"
                 "* expression-matched permutation P < 0.05;  bars = 95% bootstrap CI;  "
                 f"baseMean $\\geq$ {a.floor:g}", y=1.08, fontsize=S.FONT_SIZE)
    fig.tight_layout()
    stem = S.stamp("GSE122186xXenium", "ContrastPanel", "AllContrasts", a.date, plot="Dot", ext="")[:-1]
    for ext in ("pdf", "png"):
        f = os.path.join(a.outdir, stem + "." + ext); fig.savefig(f); print("wrote", f)
    f = os.path.join(a.outdir, stem + ".csv"); d.to_csv(f, index=False); print("wrote", f)
    print()
    print(d.to_string(index=False))


if __name__ == "__main__":
    main()
