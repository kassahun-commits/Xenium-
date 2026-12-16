#!/usr/bin/env python3
"""
MCT1i dampening heat maps — Neurons, V1.  One figure, three row sets.

Every column is measured against the SAME control (H2O_veh), so there are no
sign flips and the three columns are directly comparable:

    EtOH          EtOH_veh    / H2O_veh
    MCT1i         H2O_MCT1i   / H2O_veh
    EtOH+MCT1i    EtOH_MCT1i  / H2O_veh

Rows are ordered by the EtOH column, high to low, in every panel.

    A  all alcohol-responsive neuronal genes (ethanol raw p < threshold)
    B  immediate-early genes            — literature-defined, independent of this data
    C  H3K27ac ethanol-gained genes     — from GSE122186 bigWigs, independent of this data

B and C are chosen without reference to the Xenium data, so the fade from
column 1 to column 3 in those panels is not produced by row selection.
Panel A IS selected on the EtOH column and is therefore expected to fade
somewhat even with no drug effect; it is shown for completeness.

All paths come from CLI arguments; nothing is hardcoded.
"""
import argparse, sys
from datetime import date as _date
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mct1i_direction_style as S
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

COMPS = [("EtOH", "EtOH_veh_vs_H2O_veh"),
         ("MCT1i", "H2O_MCT1i_vs_H2O_veh"),
         ("EtOH\n+MCT1i", "EtOH_MCT1i_vs_H2O_veh")]

IEG = ["Fos", "Fosb", "Arc", "Egr1", "Egr2", "Egr3", "Npas4", "Junb", "Jun",
       "Nr4a1", "Nr4a2", "Nr4a3", "Dusp1", "Dusp5", "Bdnf", "Homer1", "Per1",
       "Btg2", "Atf3", "Nptx2", "Fosl2"]


def load(path, celltype):
    pb = pd.read_csv(path)
    out = {}
    for lab, comp in COMPS:
        s = pb[(pb.celltype == celltype) & (pb.comparison == comp)]
        if s.empty:
            raise SystemExit(f"no rows for {celltype} / {comp}")
        out[lab] = s.set_index("gene")["log2FoldChange"]
    m = pd.DataFrame(out)
    p = pb[(pb.celltype == celltype) &
           (pb.comparison == COMPS[0][1])].set_index("gene")["pvalue"]
    m["_p"] = p.reindex(m.index)
    return m.dropna(subset=[c for c, _ in [(l, 0) for l, _ in COMPS]])


def draw(ax, mat, clip, show_rows, title, cmap):
    v = mat[[l for l, _ in COMPS]].to_numpy()
    im = ax.imshow(np.clip(v, -clip, clip), cmap=cmap, vmin=-clip, vmax=clip,
                   aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(COMPS)))
    ax.set_xticklabels([l for l, _ in COMPS], fontsize=9.5)
    ax.tick_params(axis="x", length=0, pad=4)
    if show_rows:
        ax.set_yticks(range(len(mat)))
        ax.set_yticklabels(mat.index, fontsize=8.2)
        ax.tick_params(axis="y", length=0, pad=2)
    else:
        ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.6)
    ax.set_title(title, fontsize=10, pad=7, loc="left")
    return im


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pseudobulk", required=True, type=Path)
    ap.add_argument("--chip-list", required=True, type=Path)
    ap.add_argument("--celltype", default=S.CELLTYPE)
    ap.add_argument("--sig-thresh", type=float, default=0.05)
    ap.add_argument("--clip", type=float, default=S.HEAT_CLIP,
                    help="colour saturates at +/- this (default %(default)s)")
    ap.add_argument("--white-lo", type=float, default=S.HEAT_WHITE_LO)
    ap.add_argument("--white-hi", type=float, default=S.HEAT_WHITE_HI,
                    help="values between white-lo and white-hi render flat white")
    ap.add_argument("--c-plain", dest="c_plain", action="store_true", default=True,
                    help="panel C uses the plain gradient, no white band (default)")
    ap.add_argument("--c-banded", dest="c_plain", action="store_false",
                    help="give panel C the same white band as A and B")
    ap.add_argument("--c-clip", type=float, default=None,
                    help="colour limit for panel C; default fits panel C's own range")
    ap.add_argument("--n-chip", type=int, default=30)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--date", default=_date.today().isoformat())
    a = ap.parse_args()

    S.CELLTYPE = a.celltype
    S.apply()
    a.outdir.mkdir(parents=True, exist_ok=True)
    m = load(a.pseudobulk, a.celltype)
    ecol = COMPS[0][0]

    # A — alcohol-responsive, selected on the EtOH column
    A = m[m["_p"] < a.sig_thresh].sort_values(ecol, ascending=False)
    # B — IEGs, independent
    B = m.reindex([g for g in IEG if g in m.index]).sort_values(ecol, ascending=False)
    # C — H3K27ac ethanol-gained, independent
    ch = pd.read_csv(a.chip_list)
    ch = ch[ch.gene.isin(m.index)].nlargest(a.n_chip, "EtOH_effect_WT")
    C = m.reindex(ch.gene.tolist()).sort_values(ecol, ascending=False)

    cmap = S.heat_cmap(a.clip, a.white_lo, a.white_hi)
    # Panel C never gets the white band: nothing in that set exceeds ~1.9, so a
    # white band would erase it. It uses the plain gradient at a clip matched to
    # its own range, with its own colour bar so the two scales are not confused.
    c_clip = a.c_clip if a.c_clip else float(
        max(0.5, np.ceil(np.nanmax(np.abs(C[[l for l, _ in COMPS]].to_numpy())) * 2) / 2))
    cmap_c = S.heat_cmap(c_clip, None, None) if a.c_plain else cmap
    if not a.c_plain:
        c_clip = a.clip

    fig = plt.figure(figsize=(8.6, 7.4))
    gs = GridSpec(2, 3, figure=fig, width_ratios=[1.0, 1.0, 1.0],
                  height_ratios=[1, 0.040], wspace=0.55, hspace=0.30)

    im = draw(fig.add_subplot(gs[0, 0]), A, a.clip, False,
              f"A  All alcohol-responsive\n     n = {len(A)}  "
              f"({int((A[ecol]>0).sum())} up, {int((A[ecol]<0).sum())} down)", cmap)
    draw(fig.add_subplot(gs[0, 1]), B, a.clip, True,
         f"B  Immediate-early genes\n     n = {len(B)}", cmap)
    im_c = draw(fig.add_subplot(gs[0, 2]), C, c_clip, True,
                f"C  H3K27ac ethanol-gained\n     top {len(C)} (GSE122186)", cmap_c)

    cb = fig.colorbar(im, cax=fig.add_subplot(gs[1, 0:2]), orientation="horizontal")
    cb.set_label(f"A and B:  log2FC vs water,  white = |log2FC| < {a.white_hi:g},"
                 f"  saturates at ±{a.clip:g}", fontsize=8.5)
    # 0 is omitted: it sits inside the white band and collides with its edges
    cb.set_ticks([-a.clip, a.white_lo, a.white_hi, a.clip])

    cb_c = fig.colorbar(im_c, cax=fig.add_subplot(gs[1, 2]), orientation="horizontal")
    cb_c.set_label(f"C:  log2FC vs water,  no white band,\nsaturates at ±{c_clip:g}",
                   fontsize=8.5, linespacing=1.4)
    cb_c.set_ticks([-c_clip, 0, c_clip])

    for bar in (cb, cb_c):
        bar.ax.tick_params(labelsize=8.5, length=2)
        bar.outline.set_linewidth(0.6)

    fig.suptitle(f"{a.celltype} (V1) — every column vs water control (H2O_veh); "
                 f"rows ordered by the EtOH column",
                 fontsize=10.5, x=0.5, y=0.975)
    fig.text(0.5, 0.012,
             "B and C are chosen independently of this dataset. A is selected on the "
             "EtOH column and will fade somewhat even with no drug effect.",
             ha="center", fontsize=8, color="#555555", style="italic")

    base = S.stamp("MCT1iDampening", "Heatmap3Sets", "EtOHvsMCT1i", a.date,
                   extra=S.band_tag(a.white_lo, a.white_hi, a.clip)
                   + ("Cplain" if a.c_plain else ""), ext="")[:-1]
    for ext in ("pdf", "png"):
        p = a.outdir / f"{base}.{ext}"
        fig.savefig(p, dpi=S.DPI, bbox_inches="tight"); print("wrote", p.resolve())
    plt.close(fig)

    rows = []
    for panel, df in [("A_alcohol_responsive", A), ("B_IEG", B), ("C_H3K27ac_gained", C)]:
        d = df[[l for l, _ in COMPS]].copy()
        d.columns = [c for _, c in COMPS]
        d.insert(0, "panel", panel); d.insert(1, "gene", d.index)
        d.insert(2, "row_order", range(1, len(d) + 1))
        rows.append(d.reset_index(drop=True))
    out = pd.concat(rows, ignore_index=True)
    p = a.outdir / f"{base}.csv"
    out.to_csv(p, index=False); print("wrote", p.resolve())
    for panel, df in [("A", A), ("B", B), ("C", C)]:
        up = df[df[ecol] > 0]
        print(f"  {panel}: n={len(df):3d}  median EtOH {df[ecol].median():+.2f} "
              f"-> EtOH+MCT1i {df[COMPS[2][0]].median():+.2f}  "
              f"| ethanol-UP rows median EtOH {up[ecol].median():+.2f} "
              f"-> {up[COMPS[2][0]].median():+.2f}")


if __name__ == "__main__":
    main()
