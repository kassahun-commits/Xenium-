#!/usr/bin/env python3
"""
Global contrast heat maps — four contrasts, three row sets.  Naomi's 2026-12-16 notes.

Columns (identical in every panel):
    EtOH         EtOH_veh    / H2O_veh
    MCT1i        H2O_MCT1i   / H2O_veh
    EtOH+MCT1i   EtOH_MCT1i  / H2O_veh
    E+M / EtOH   EtOH_MCT1i  / EtOH_veh     <- different reference, see below

The first three share H2O_veh, so they all mean "distance from water".  The
fourth is referenced to ethanol instead, so it does NOT mean that; it is drawn
after a gap and labelled separately.

Row sets:
    A  union      — significant in ANY of the four contrasts
    B  anchored   — significant in MCT1i vs control
    C  anchored   — significant in EtOH+MCT1i vs EtOH

Significance comes from the cell-level Wilcoxon table (padj < --sig-thresh).
That test treats cells as replicates with n = 2 vs 2 mice, so its p-values are
inflated; the figure states this.  Rows are ordered by each panel's anchor
column (panel A by the EtOH column).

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

# label, test group, reference group
COMPS = [("EtOH",        "EtOH_veh",   "H2O_veh"),
         ("MCT1i",       "H2O_MCT1i",  "H2O_veh"),
         ("EtOH\n+MCT1i", "EtOH_MCT1i", "H2O_veh"),
         ("E+M /\nEtOH",  "EtOH_MCT1i", "EtOH_veh")]
LABELS = [c[0] for c in COMPS]
SPLIT_AFTER = 3          # columns 1-3 share H2O_veh; column 4 does not


def load(path, celltype):
    cl = pd.read_csv(path)
    need = {"subtype", "test", "reference", "gene", "logfc", "padj"}
    missing = need - set(cl.columns)
    if missing:
        raise SystemExit(f"{path}: missing columns {sorted(missing)}")
    lfc, pad = {}, {}
    for lab, t, r in COMPS:
        s = cl[(cl.subtype == celltype) & (cl.test == t) & (cl.reference == r)]
        if s.empty:
            raise SystemExit(f"no rows for {celltype} / {t} vs {r}")
        s = s.set_index("gene")
        lfc[lab] = s["logfc"]
        pad[lab] = s["padj"]
    return pd.DataFrame(lfc), pd.DataFrame(pad)


def draw(ax, mat, clip, title, cmap):
    v = mat[LABELS].to_numpy()
    im = ax.imshow(np.clip(v, -clip, clip), cmap=cmap, vmin=-clip, vmax=clip,
                   aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(LABELS)))
    ax.set_xticklabels(LABELS, fontsize=9)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.set_yticks([])
    # mark that the last column has a different reference
    ax.axvline(SPLIT_AFTER - 0.5, color="white", lw=3.0, zorder=5)
    ax.axvline(SPLIT_AFTER - 0.5, color="#333333", lw=1.0, zorder=6)
    for s in ax.spines.values():
        s.set_linewidth(0.6)
    ax.set_title(title, fontsize=9, pad=7, loc="left")
    return im


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--celllevel", required=True, type=Path,
                    help="cell-level Wilcoxon DE table")
    ap.add_argument("--celltype", default=S.CELLTYPE)
    ap.add_argument("--sig-thresh", type=float, default=S.WILCOX_PADJ,
                    help="Wilcoxon padj cutoff (default %(default)s)")
    ap.add_argument("--lfc-thresh", type=float, default=S.WILCOX_LFC,
                    help="minimum |log2FC|; required because the Wilcoxon treats cells "
                         "as replicates (default %(default)s)")
    ap.add_argument("--clip", type=float, default=S.HEAT_CLIP)
    ap.add_argument("--white-lo", type=float, default=S.HEAT_WHITE_LO)
    ap.add_argument("--white-hi", type=float, default=S.HEAT_WHITE_HI)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--date", default=_date.today().isoformat())
    a = ap.parse_args()

    S.CELLTYPE = a.celltype
    S.apply()
    a.outdir.mkdir(parents=True, exist_ok=True)
    lfc, pad = load(a.celllevel, a.celltype)
    sig = (pad < a.sig_thresh) & (lfc.abs() >= a.lfc_thresh)

    sets = [
        ("A", "union — significant in any contrast",
         sig.any(axis=1), LABELS[0]),
        ("B", f"anchored on {LABELS[1]} vs control",
         sig[LABELS[1]], LABELS[1]),
        ("C", f"anchored on {LABELS[3].replace(chr(10), ' ')}",
         sig[LABELS[3]], LABELS[3]),
    ]

    cmap = S.heat_cmap(a.clip, a.white_lo, a.white_hi)
    fig = plt.figure(figsize=(9.4, 7.0))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1, 0.042],
                  wspace=0.42, hspace=0.26)

    rows, im = [], None
    for i, (tag, desc, mask, order_by) in enumerate(sets):
        m = lfc[mask.fillna(False).to_numpy()].sort_values(order_by, ascending=False)
        up = int((m[order_by] > 0).sum()); dn = int((m[order_by] < 0).sum())
        im = draw(fig.add_subplot(gs[0, i]), m, a.clip,
                  f"{tag}  {desc}\n     n = {len(m)}   {up} up, {dn} down", cmap)
        d = m.copy()
        d.columns = [f"log2FC_{t}_vs_{r}" for _, t, r in COMPS]
        d.insert(0, "panel", tag); d.insert(1, "gene", d.index)
        d.insert(2, "row_order", range(1, len(d) + 1))
        rows.append(d.reset_index(drop=True))

    cb = fig.colorbar(im, cax=fig.add_subplot(gs[1, 1]), orientation="horizontal")
    cb.set_label(f"log2FC,  white = |log2FC| < {a.white_hi:g},"
                 f"  saturates at ±{a.clip:g}", fontsize=8.8)
    cb.set_ticks([-a.clip, a.white_lo, a.white_hi, a.clip])
    cb.ax.tick_params(labelsize=8.5, length=2)
    cb.outline.set_linewidth(0.6)

    fig.suptitle(
        f"{a.celltype} (V1) — first three columns vs water control (H2O_veh); "
        f"last column vs ethanol, after the divider\n"
        f"rows = cell-level Wilcoxon padj < {a.sig_thresh:g} AND |log2FC| \u2265 "
        f"{a.lfc_thresh:g}; that test treats cells as replicates (n = 2 vs 2 mice), "
        f"so the effect-size floor is required",
        fontsize=9.2, x=0.5, y=0.985, linespacing=1.6)
    fig.text(0.5, 0.008,
             "Rows in B and C are selected on a column shown in the same panel, so that "
             "column is not independent evidence; see the planning notes.",
             ha="center", fontsize=8, color="#555555", style="italic")

    base = S.stamp("MCT1iContrasts", "Heatmap4Col3Sets", "AllContrasts", a.date,
                   extra=S.band_tag(a.white_lo, a.white_hi, a.clip)
                   + f"wilcoxPadj{S._num(a.sig_thresh)}Lfc{S._num(a.lfc_thresh)}",
                   ext="")[:-1]
    for ext in ("pdf", "png"):
        p = a.outdir / f"{base}.{ext}"
        fig.savefig(p, dpi=S.DPI, bbox_inches="tight"); print("wrote", p.resolve())
    plt.close(fig)
    p = a.outdir / f"{base}.csv"
    pd.concat(rows, ignore_index=True).to_csv(p, index=False)
    print("wrote", p.resolve())
    for tag, desc, mask, _ in sets:
        print(f"  {tag}: n={int(mask.fillna(False).sum()):5d}  {desc}")


if __name__ == "__main__":
    main()
