#!/usr/bin/env python3
"""
MCT1i direction / DAC figure — Neurons only, no top-N gene selection.

Answers two questions the committee raised:
  (1) Do MCT1i-affected genes mostly go up or down?
  (2) Why did BOTH EtOH-up and EtOH-down genes look "dampened" on the V1 heatmap?

Panels
  A  EtOH effect vs MCT1i rescue effect (EtOH_MCT1i vs EtOH_veh), all genes.
     These two contrasts SHARE the EtOH_veh group with opposite sign, which
     forces r = -0.5 under pure noise. That null line is drawn.
  B  EtOH effect vs MCT1i alone (H2O_MCT1i vs H2O_veh) — the control.
     Shares H2O_veh on the same side, forcing r = +0.5 under pure noise.
  C  Dampening toward baseline for EtOH-up vs EtOH-down genes, with the
     MCT1i-alone control pair. This is the selection-free version of the
     heatmap question.

All paths come from CLI arguments; nothing is hardcoded.
"""
import argparse, sys
from datetime import date as _date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mct1i_direction_style as S
import matplotlib.pyplot as plt

E_COMP  = "EtOH_veh_vs_H2O_veh"
EM_COMP = "EtOH_MCT1i_vs_EtOH_veh"
M_COMP  = "H2O_MCT1i_vs_H2O_veh"


def load_pseudobulk(path, celltype):
    pb = pd.read_csv(path)
    need = {"celltype", "comparison", "gene", "log2FoldChange", "padj"}
    missing = need - set(pb.columns)
    if missing:
        raise SystemExit(f"{path}: missing columns {sorted(missing)}")
    out = {}
    for key, comp in [("E", E_COMP), ("EM", EM_COMP), ("M", M_COMP)]:
        s = pb[(pb.celltype == celltype) & (pb.comparison == comp)]
        if s.empty:
            raise SystemExit(f"{path}: no rows for celltype={celltype} comparison={comp}")
        out[key] = s.set_index("gene")[["log2FoldChange", "padj"]].rename(
            columns={"log2FoldChange": key, "padj": f"padj_{key}"})
    j = out["E"].join(out["EM"], how="inner").join(out["M"], how="inner")
    return j.dropna(subset=["E", "EM", "M"])


def heatmap_selection(path, celltype):
    """Reproduce build_heatmaps_crossCT.py's top-50 up / top-50 down selection."""
    if path is None:
        return [], []
    cl = pd.read_csv(path)
    s = cl[(cl.subtype == celltype) & (cl.test == "EtOH_veh") & (cl.reference == "H2O_veh")]
    if s.empty:
        return [], []
    s = s.set_index("gene")
    sig = s[(s.logfc.abs() >= S.SEL_LFC) & (s.padj < S.SEL_PADJ)]
    up = sig[sig.logfc > 0].nlargest(S.TOP_N_HEATMAP, "logfc").index.tolist()
    dn = sig[sig.logfc < 0].nsmallest(S.TOP_N_HEATMAP, "logfc").index.tolist()
    return up, dn


def scatter_panel(ax, j, ycol, title, null_r, null_slope, top_up, top_dn, sigcol):
    x, y = j["E"].to_numpy(), j[ycol].to_numpy()
    ax.axhline(0, color=S.C_ZERO, lw=0.6, zorder=1)
    ax.axvline(0, color=S.C_ZERO, lw=0.6, zorder=1)
    ax.scatter(x, y, s=3, c=S.C_BG, alpha=0.45, lw=0, zorder=2, rasterized=True)
    sig = j[j[sigcol] < S.PADJ_CUTOFF]
    ax.scatter(sig["E"], sig[ycol], s=7, c=S.C_SIG, alpha=0.85, lw=0, zorder=3,
               label=f"padj < {S.PADJ_CUTOFF} (n={len(sig)})")
    hi = np.nanpercentile(np.abs(np.r_[x, y]), 99.5)
    lim = (-hi, hi)
    xs = np.array(lim)
    ax.plot(xs, null_slope * xs, color=S.C_NULL, lw=1.3, ls="--", zorder=4,
            label=f"shared-group null (r={null_r:+.1f})")
    if top_up:
        g = [t for t in top_up if t in j.index]
        ax.scatter(j.loc[g, "E"], j.loc[g, ycol], s=16, facecolors="none",
                   edgecolors=S.C_TOPUP, lw=0.7, zorder=5,
                   label=f"heatmap top-{S.TOP_N_HEATMAP} up (n={len(g)})")
    if top_dn:
        g = [t for t in top_dn if t in j.index]
        ax.scatter(j.loc[g, "E"], j.loc[g, ycol], s=16, facecolors="none",
                   edgecolors=S.C_TOPDN, lw=0.7, zorder=5,
                   label=f"heatmap top-{S.TOP_N_HEATMAP} down (n={len(g)})")
    r = np.corrcoef(x, y)[0, 1]
    ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_aspect("equal")
    ax.set_title(f"{title}\nobserved r = {r:+.3f}   (null {null_r:+.1f})", loc="left")
    ax.legend(loc="upper right", frameon=False, handletextpad=0.4,
              borderpad=0.2, labelspacing=0.3, fontsize=6.4, markerscale=1.1)
    return r


def damp_panel(ax, j):
    """Dampening toward baseline, sign-corrected so positive = moved back to baseline."""
    up = j[j["E"] > S.ETOH_BIN_LFC]
    dn = j[j["E"] < -S.ETOH_BIN_LFC]
    series = [(-up["EM"], "EtOH-up", S.C_UP, "MCT1i rescue"),
              (dn["EM"],  "EtOH-down", S.C_DOWN, "MCT1i rescue"),
              (-up["M"],  "EtOH-up", S.C_CTRL, "MCT1i alone"),
              (dn["M"],   "EtOH-down", S.C_CTRL, "MCT1i alone")]
    data = [s.to_numpy() for s, *_ in series]
    pos = [0, 1, 2.6, 3.6]
    bp = ax.boxplot(data, positions=pos, widths=0.62, showfliers=False,
                    patch_artist=True, medianprops=dict(color="black", lw=1.2))
    for patch, (_, _, col, _) in zip(bp["boxes"], series):
        patch.set_facecolor(col); patch.set_alpha(0.75); patch.set_linewidth(0.8)
    ax.axhline(0, color=S.C_ZERO, lw=0.8, ls=":")
    ax.set_xticks(pos)
    ax.set_xticklabels([f"EtOH-up\nn={len(up)}", f"EtOH-down\nn={len(dn)}",
                        f"EtOH-up\nn={len(up)}", f"EtOH-down\nn={len(dn)}"])
    ax.set_ylabel("dampening toward baseline (log2FC)")
    u = stats.mannwhitneyu(-up["EM"], dn["EM"])
    ax.set_title("C  Is the dampening asymmetric?\n"
                 f"rescue: up {(-up['EM']).median():+.3f} vs down {dn['EM'].median():+.3f}, "
                 f"MWU p={u.pvalue:.2g}", loc="left")
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + (hi - lo) * 0.14)
    yl = ax.get_ylim()[1]
    ax.text(0.5, yl, "MCT1i rescue (E+M vs EtOH)", ha="center", va="top", fontsize=7.5)
    ax.text(3.1, yl, "MCT1i alone (control)", ha="center", va="top", fontsize=7.5, color="#555")
    stats_rows = []
    for s, lab, _, grp in series:
        stats_rows.append(dict(panel="C", group=grp, bin=lab, n=len(s),
                               median=float(s.median()), mean=float(s.mean())))
    stats_rows.append(dict(panel="C", group="MCT1i rescue", bin="up_vs_down_MWU",
                           n=len(up) + len(dn), median=np.nan, mean=np.nan,
                           pvalue=float(u.pvalue)))
    return stats_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pseudobulk", required=True, type=Path)
    ap.add_argument("--celllevel", type=Path, default=None,
                    help="cell-level DE table, to outline the heatmap's top-N genes")
    ap.add_argument("--celltype", default=S.CELLTYPE)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--date", default=_date.today().isoformat())
    a = ap.parse_args()

    S.CELLTYPE = a.celltype
    S.apply()
    a.outdir.mkdir(parents=True, exist_ok=True)

    j = load_pseudobulk(a.pseudobulk, a.celltype)
    top_up, top_dn = heatmap_selection(a.celllevel, a.celltype)

    fig, axes = plt.subplots(1, 3, figsize=S.FIGSIZE)
    rA = scatter_panel(axes[0], j, "EM",
                       "A  MCT1i rescue vs EtOH effect",
                       -0.5, -1.0, top_up, top_dn, "padj_EM")
    axes[0].set_xlabel("EtOH effect  log2FC (EtOH_veh / H2O_veh)")
    axes[0].set_ylabel("MCT1i rescue  log2FC (EtOH_MCT1i / EtOH_veh)")

    rB = scatter_panel(axes[1], j, "M",
                       "B  MCT1i alone vs EtOH effect  (control)",
                       +0.5, +1.0, top_up, top_dn, "padj_M")
    axes[1].set_xlabel("EtOH effect  log2FC (EtOH_veh / H2O_veh)")
    axes[1].set_ylabel("MCT1i alone  log2FC (H2O_MCT1i / H2O_veh)")

    srows = damp_panel(axes[2], j)

    sig = j[j.padj_EM < S.PADJ_CUTOFF]
    nup, ndn = int((sig.EM > 0).sum()), int((sig.EM < 0).sum())
    bt = stats.binomtest(nup, nup + ndn, 0.5).pvalue if nup + ndn else np.nan
    fig.suptitle(f"{a.celltype} — MCT1i effect direction and the shared-group artifact   |   "
                 f"MCT1i-significant genes: {nup} up / {ndn} down "
                 f"({nup/(nup+ndn)*100:.0f}% up, sign test p={bt:.2g})",
                 x=0.005, ha="left", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))

    base = S.stamp("MCT1iDirection", "3Panel", "EtOHvsMCT1i", a.date, ext="")[:-1]
    for ext in ("pdf", "png"):
        p = a.outdir / f"{base}.{ext}"
        fig.savefig(p, dpi=S.DPI, bbox_inches="tight")
        print("wrote", p.resolve())
    plt.close(fig)

    src = j.reset_index().rename(columns={
        "index": "gene", "E": f"log2FC_{E_COMP}", "EM": f"log2FC_{EM_COMP}",
        "M": f"log2FC_{M_COMP}", "padj_E": f"padj_{E_COMP}",
        "padj_EM": f"padj_{EM_COMP}", "padj_M": f"padj_{M_COMP}"})
    src["EtOH_bin"] = np.where(j["E"].to_numpy() > S.ETOH_BIN_LFC, "EtOH-up",
                      np.where(j["E"].to_numpy() < -S.ETOH_BIN_LFC, "EtOH-down", "unchanged"))
    src["in_heatmap_top50_up"] = src["gene"].isin(top_up)
    src["in_heatmap_top50_down"] = src["gene"].isin(top_dn)
    p = a.outdir / f"{base}.csv"
    src.to_csv(p, index=False); print("wrote", p.resolve())

    srows += [dict(panel="A", group="correlation", bin="E_vs_EM", n=len(j),
                   median=np.nan, mean=float(rA), pvalue=np.nan),
              dict(panel="B", group="correlation", bin="E_vs_M", n=len(j),
                   median=np.nan, mean=float(rB), pvalue=np.nan),
              dict(panel="title", group="MCT1i_significant", bin="up", n=nup,
                   median=np.nan, mean=np.nan, pvalue=float(bt)),
              dict(panel="title", group="MCT1i_significant", bin="down", n=ndn,
                   median=np.nan, mean=np.nan, pvalue=float(bt))]
    p = a.outdir / f"{base}_stats.csv"
    pd.DataFrame(srows).to_csv(p, index=False); print("wrote", p.resolve())


if __name__ == "__main__":
    main()
