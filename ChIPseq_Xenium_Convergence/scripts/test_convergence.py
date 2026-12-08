#!/usr/bin/env python3
"""Test whether ACSS2-dependent alcohol-acetylation genes are selectively moved by MCT1i.

Design
------
Mews et al. 2019 (GSE122186) define, per histone mark, which Xenium-panel gene
promoters gain acetylation after ethanol in WT hippocampus, and which of those
gains fail to occur under ACSS2 knockdown ("ACSS2-dependent"). Those gene sets are
defined entirely in the external data, so testing them in the Xenium data is not
circular.

Two readouts of the ChIP-seq are used because each is flawed differently:

  binary      presence/absence of a called peak in a TSS +/- window. Conservative,
              but saturated - most panel promoters carry a peak in all four
              conditions - so only ~100 genes ever change state.
  continuous  quantile-normalised best peak score at the TSS, scored across the
              four conditions of a mark. Quantile normalisation removes the
              between-condition shift caused by independent peak calling on
              merged tracks of differing depth. Covers ~3,700 genes.

Neither supports a p-value on the acetylation side: the deposited tracks are
merged per condition, so n = 1 per cell of the 2x2.

Statistics reported here are on the TRANSCRIPTOMIC side only, where the Xenium
data has 2-3 mice per group:
  - Mann-Whitney U on Xenium log2FC, ACSS2-dependent vs ACSS2-independent genes
  - the same against all other panel genes
  - rank correlation of the continuous acetylation delta against Xenium log2FC
  - a label-permutation null for the median shift

All paths come from the command line. No hardcoded paths.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convergence_style as S  # noqa: E402

MARKS = ["H3K27ac", "H3K9ac"]
N_PERM = 10000
RNG = np.random.default_rng(0)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--acetyl-matrix", required=True)
    p.add_argument("--xenium-de", required=True, help="pseudobulk DESeq2 results csv")
    p.add_argument("--contrast", default="EtOH_MCT1i_vs_EtOH_veh")
    p.add_argument("--celltypes", default="Neuron,Astrocyte")
    p.add_argument("--mode", default="dm", choices=["dm", "raw"],
                   help="dm = depth-matched peak calls (default), raw = as deposited")
    p.add_argument("--min-basemean", type=float, default=50.0,
                   help="drop genes below this DESeq2 baseMean (default 50). "
                        "Genes that only gain a peak after EtOH skew to low expression, "
                        "where both the peak call and the log2FC estimate are unstable.")
    p.add_argument("--floors", default="0,50,100,250",
                   help="comma-separated baseMean floors for the sensitivity sweep")
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    return p.parse_args()


def quantile_normalise(df):
    """Quantile-normalise columns of a DataFrame, NaNs preserved."""
    ranks = df.rank(method="average")
    mean_sorted = np.nanmean(np.sort(df.to_numpy(), axis=0), axis=1)
    n = df.notna().sum()
    out = pd.DataFrame(index=df.index, columns=df.columns, dtype=float)
    for c in df.columns:
        valid = df[c].notna()
        q = (ranks.loc[valid, c] - 1) / max(n[c] - 1, 1)
        pos = q * (len(mean_sorted) - 1)
        out.loc[valid, c] = np.interp(pos, np.arange(len(mean_sorted)), mean_sorted)
    return out


def gene_sets(acet, mark, mode):
    """Binary ACSS2-dependent / -independent gene sets for one mark."""
    c = lambda g, t: acet[f"{mark}_{g}_{t}_{mode}"].astype(bool)
    gain_wt = c("WT", "EtOH") & ~c("WT", "Untreated")
    gain_kd = c("KD", "EtOH") & ~c("KD", "Untreated")
    dep = gain_wt & ~gain_kd
    indep = gain_wt & gain_kd
    return dep, indep, gain_wt


def continuous_delta(acet, mark):
    """Quantile-normalised acetylation delta: (WT EtOH effect) - (KD EtOH effect)."""
    cols = {f"{g}.{t}": f"{mark}_{g}_{t}_score"
            for g in ["WT", "KD"] for t in ["Untreated", "EtOH"]}
    raw = acet[list(cols.values())].copy()
    raw.columns = list(cols.keys())
    qn = quantile_normalise(raw)
    d_wt = qn["WT.EtOH"] - qn["WT.Untreated"]
    d_kd = qn["KD.EtOH"] - qn["KD.Untreated"]
    return d_wt, d_kd, d_wt - d_kd


def perm_null(values, labels, n_perm=N_PERM, strata=None):
    """Two-sided permutation p for the difference in medians between label groups.

    With `strata` (e.g. baseMean deciles), labels are resampled within stratum, so
    the null preserves the expression profile of the labelled set. Without it the
    null is a plain label shuffle.
    """
    assert not np.isnan(values).any(), "NaN in values would silently break the test"
    obs = np.median(values[labels]) - np.median(values[~labels])
    k = int(labels.sum())
    n = len(values)
    if strata is None:
        null = np.empty(n_perm)
        for i in range(n_perm):
            m = np.zeros(n, bool)
            m[RNG.permutation(n)[:k]] = True
            null[i] = np.median(values[m]) - np.median(values[~m])
    else:
        want = pd.Series(strata[labels]).value_counts()
        pool = {d: np.flatnonzero((strata == d) & ~labels) for d in want.index}
        null = np.empty(n_perm)
        for i in range(n_perm):
            pick = np.concatenate([RNG.choice(pool[d], c, replace=False)
                                   for d, c in want.items()])
            m = np.zeros(n, bool); m[pick] = True
            null[i] = np.median(values[m]) - np.median(values[~m])
    cnt = int((np.abs(null - null.mean()) >= abs(obs - null.mean())).sum())
    z = (obs - null.mean()) / null.std() if null.std() > 0 else np.nan
    return obs, (cnt + 1) / (n_perm + 1), float(z), float(null.mean()), float(null.std())


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    acet = pd.read_csv(a.acetyl_matrix).set_index("gene")
    de_all = pd.read_csv(a.xenium_de)
    de_all = de_all[de_all.comparison == a.contrast]
    floors = [float(x) for x in a.floors.split(",")]

    sweep, main_rows, genesets = [], [], []
    for ct in a.celltypes.split(","):
        de = de_all[de_all.celltype == ct].set_index("gene")
        common = acet.index.intersection(de.index)
        print(f"\n{'='*74}\n{ct}  |  {a.contrast}  |  {len(common)} genes on panel with a refGene TSS")

        for mark in MARKS:
            d_wt_all, d_kd_all, delta_all = continuous_delta(acet, mark)

            for floor in floors:
                sub = de.loc[common]
                sub = sub[sub.baseMean >= floor]
                dep, indep, gain = (s_.reindex(sub.index).fillna(False)
                                    for s_ in gene_sets(acet, mark, a.mode))
                lfc = sub.log2FoldChange
                if dep.sum() < 10:
                    print(f"  {mark} floor={floor:<6g} n_dep={dep.sum()} -- too few, skipped")
                    continue
                v, lab = lfc.to_numpy(), dep.to_numpy()
                dec = pd.qcut(sub.baseMean.rank(method="first"), 10, labels=False).to_numpy()
                obs, p_plain, z_plain, _, _ = perm_null(v, lab)
                obs2, p_strat, z_strat, nm, ns = perm_null(v, lab, strata=dec)
                mwu = stats.mannwhitneyu(v[lab], v[~lab]).pvalue
                mwu_di = (stats.mannwhitneyu(lfc[dep], lfc[indep]).pvalue
                          if indep.sum() >= 5 else np.nan)
                row = dict(celltype=ct, mark=mark, mode=a.mode, contrast=a.contrast,
                           basemean_floor=floor, n_genes=len(sub),
                           n_dependent=int(dep.sum()), n_independent=int(indep.sum()),
                           median_lfc_dependent=float(np.median(v[lab])),
                           median_lfc_other=float(np.median(v[~lab])),
                           median_lfc_independent=float(lfc[indep].median()) if indep.sum() else np.nan,
                           median_shift=float(obs),
                           perm_p=float(p_plain), perm_z=z_plain,
                           perm_p_exprmatched=float(p_strat), perm_z_exprmatched=z_strat,
                           MWU_dep_vs_other_p=float(mwu), MWU_dep_vs_indep_p=float(mwu_di))
                ok = delta_all.reindex(sub.index).notna() & lfc.notna()
                if ok.sum() >= 50:
                    rho, prho = stats.spearmanr(delta_all.reindex(sub.index)[ok], lfc[ok])
                    row.update(spearman_rho=float(rho), spearman_p=float(prho),
                               n_continuous=int(ok.sum()))
                sweep.append(row)
                tag = "  <-- primary" if floor == a.min_basemean else ""
                print(f"  {mark} floor={floor:<6g} n_dep={dep.sum():<4} "
                      f"medDep={np.median(v[lab]):+.3f} medOther={np.median(v[~lab]):+.3f} "
                      f"shift={obs:+.3f} perm_p={p_plain:.4f} "
                      f"exprmatched_p={p_strat:.4f} (z={z_strat:+.2f}) "
                      f"MWU={mwu:.4f}{tag}")
                if floor == a.min_basemean:
                    main_rows.append(row)
                    genesets.append(pd.DataFrame({
                        "gene": sub.index, "celltype": ct, "mark": mark,
                        "basemean_floor": floor,
                        "set": np.where(dep, "ACSS2_dependent",
                               np.where(indep, "ACSS2_independent", "not_EtOH_gained")),
                        "xenium_log2FC": lfc.to_numpy(),
                        "xenium_padj": sub.padj.to_numpy(),
                        "xenium_baseMean": sub.baseMean.to_numpy(),
                        "acetyl_qn_delta_WT": d_wt_all.reindex(sub.index).to_numpy(),
                        "acetyl_qn_delta_KD": d_kd_all.reindex(sub.index).to_numpy(),
                        "acetyl_qn_delta_diff": delta_all.reindex(sub.index).to_numpy(),
                    }).query("set != 'not_EtOH_gained'"))

    stem = f"GSE122186xXenium_ConvergenceTest_{a.contrast}_{S.PROJECT}_{a.date}"
    f1 = os.path.join(a.outdir, stem + "_stats_floorsweep.csv")
    f2 = os.path.join(a.outdir, stem + "_genesets.csv")
    pd.DataFrame(sweep).to_csv(f1, index=False)
    pd.concat(genesets).sort_values(["celltype", "mark", "xenium_log2FC"]).to_csv(f2, index=False)
    print(f"\nprimary floor = {a.min_basemean}  (sweep over {floors})")
    print(f"wrote {f1}\nwrote {f2}")


if __name__ == "__main__":
    main()
