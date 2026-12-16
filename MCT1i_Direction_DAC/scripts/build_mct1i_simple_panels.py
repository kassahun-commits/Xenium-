#!/usr/bin/env python3
"""
MCT1i dampening figure on shared-baseline axes (Naomi's design, 2026-12-15).

Every axis is measured against the SAME reference, H2O_veh, so both axes mean
"how far is this gene from water":

    x  = log2FC  EtOH_veh    / H2O_veh      what ethanol did
    y  = log2FC  EtOH_MCT1i  / H2O_veh      panel A: what ethanol + MCT1i did
         log2FC  H2O_MCT1i   / H2O_veh      panel B: what MCT1i alone did  (control)

Reference lines, labelled on the plot:
    y = x    MCT1i changed nothing (combo sits exactly where ethanol sits)
    y = 0    back at water = ethanol effect fully blocked
    orange   the observed fit; its slope is the fraction of the ethanol effect left
    faint    slope 0.5, what the shared H2O_veh baseline produces on its own

Red  = genes significantly UP with ethanol;  blue = significantly DOWN.
Threshold set by --sig-col (pvalue = raw, default) and --sig-thresh.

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

E_COMP   = "EtOH_veh_vs_H2O_veh"
EMH_COMP = "EtOH_MCT1i_vs_H2O_veh"
M_COMP   = "H2O_MCT1i_vs_H2O_veh"
NULL_SLOPE = 0.5          # forced by the shared H2O_veh reference


def load(path, celltype, sig_col):
    pb = pd.read_csv(path)
    for col in ("celltype", "comparison", "gene", "log2FoldChange", sig_col):
        if col not in pb.columns:
            raise SystemExit(f"{path}: missing column {col!r}")
    out = {}
    for key, comp in [("x", E_COMP), ("y", EMH_COMP), ("m", M_COMP)]:
        s = pb[(pb.celltype == celltype) & (pb.comparison == comp)]
        if s.empty:
            raise SystemExit(f"no rows for celltype={celltype} comparison={comp}")
        out[key] = s.set_index("gene")[["log2FoldChange", sig_col]].rename(
            columns={"log2FoldChange": key, sig_col: f"sig_{key}"})
    j = out["x"].join(out["y"], how="inner").join(out["m"], how="inner")
    return j.dropna(subset=["x", "y", "m"])


def panel(ax, j, ycol, ytitle, ylab_what, zero_label, title, sig_thresh, show_null):
    up = j[(j["sig_x"] < sig_thresh) & (j["x"] > 0)]
    dn = j[(j["sig_x"] < sig_thresh) & (j["x"] < 0)]
    other = j.drop(up.index.union(dn.index))
    hi = float(np.nanpercentile(np.abs(np.r_[j["x"], j[ycol]]), 99.3))
    lim = (-hi, hi)
    xs = np.array(lim)

    # ---- reference lines, drawn under the points -------------------------
    ax.plot(xs, xs, color="#444444", lw=1.3, ls="-", zorder=3)
    ax.text(hi * 0.74, hi * 0.74, "MCT1i changed nothing", color="#444444",
            fontsize=8, ha="center", va="bottom", rotation=45,
            rotation_mode="anchor", transform_rotates_text=True, zorder=6)
    ax.axhline(0, color="#1A7F4B", lw=1.3, ls="-", zorder=3)
    ax.text(-hi * 0.97, 0, zero_label, color="#1A7F4B", fontsize=8,
            ha="left", va="bottom", zorder=6)
    if show_null:
        ax.plot(xs, NULL_SLOPE * xs, color="#9E9E9E", lw=1.1, ls=(0, (4, 3)), zorder=3)

    # ---- points ----------------------------------------------------------
    ax.scatter(other["x"], other[ycol], s=4, c=S.C_BG, alpha=0.40, lw=0,
               rasterized=True, zorder=4, label=f"not significant (n={len(other)})")
    ax.scatter(up["x"], up[ycol], s=15, c=S.C_UP, alpha=0.9, lw=0, zorder=5,
               label=f"UP with ethanol (n={len(up)})")
    ax.scatter(dn["x"], dn[ycol], s=15, c=S.C_DOWN, alpha=0.9, lw=0, zorder=5,
               label=f"DOWN with ethanol (n={len(dn)})")

    # ---- observed fit ----------------------------------------------------
    slope, icept = np.polyfit(j["x"], j[ycol], 1)
    ax.plot(xs, slope * xs + icept, color=S.C_NULL, lw=2.0, zorder=7)
    ax.text(hi * 0.72, slope * hi * 0.72 + icept - hi * 0.045,
            f"your data: slope {slope:.2f}", color=S.C_NULL, fontsize=8.4,
            fontweight="bold", ha="center", va="top",
            rotation=np.degrees(np.arctan(slope)), rotation_mode="anchor",
            transform_rotates_text=True, zorder=8)

    ax.axvline(0, color="#CCCCCC", lw=0.6, zorder=1)
    ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_aspect("equal")
    ax.set_title(title, loc="left", fontsize=10)
    ax.set_xlabel("what ETHANOL did, vs water\n"
                  "$\\leftarrow$ lowered          raised $\\rightarrow$\n"
                  f"log2FC ({E_COMP})", fontsize=8.2, linespacing=1.4)
    ax.set_ylabel(f"what {ylab_what} did, vs water\n"
                  "$\\leftarrow$ lowered          raised $\\rightarrow$\n"
                  f"log2FC ({ytitle})", fontsize=8.2, linespacing=1.4)
    ax.legend(loc="lower right", frameon=False, fontsize=7.2, labelspacing=0.35,
              handletextpad=0.4, borderpad=0.2, markerscale=1.3)
    return slope, len(up), len(dn)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pseudobulk", required=True, type=Path)
    ap.add_argument("--celltype", default=S.CELLTYPE)
    ap.add_argument("--sig-col", default="pvalue", choices=["pvalue", "padj"])
    ap.add_argument("--sig-thresh", type=float, default=0.05)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--date", default=_date.today().isoformat())
    a = ap.parse_args()

    S.CELLTYPE = a.celltype
    S.apply()
    a.outdir.mkdir(parents=True, exist_ok=True)
    j = load(a.pseudobulk, a.celltype, a.sig_col)

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.6))
    sA, nup, ndn = panel(
        axes[0], j, "y", EMH_COMP, "ETHANOL + MCT1i",
        "back at water = ethanol effect fully blocked",
        "A   Does MCT1i dampen the ethanol effect?", a.sig_thresh, show_null=True)
    sB, _, _ = panel(
        axes[1], j, "m", M_COMP, "MCT1i ALONE",
        "no effect  ← what the model predicts",
        "B   Control: MCT1i with no ethanol", a.sig_thresh, show_null=True)

    exp = int(len(j) * a.sig_thresh)
    head = (f"{a.celltype} (V1) — everything measured against the same baseline (H2O_veh)\n"
            f"Red/blue = ethanol {a.sig_col} < {a.sig_thresh}: {nup} up, {ndn} down of {len(j)} genes")
    if a.sig_col == "pvalue":
        head += (f"  —  NOTE: ~{exp} genes are expected at raw p<{a.sig_thresh} by chance, "
                 f"so this set is NOT corrected for multiple testing")
    head += (f"\nGrey dashed line = slope {NULL_SLOPE:.1f}, the slope the shared H2O_veh "
             f"baseline produces on its own.  Observed: A {sA:.2f}, B {sB:.2f}")
    fig.suptitle(head, x=0.005, ha="left", fontsize=9, linespacing=1.6)
    fig.tight_layout(rect=(0, 0, 1, 0.88))

    base = S.stamp("MCT1iDampening", "2PanelSharedBaseline", "EtOHvsMCT1i", a.date, ext="")[:-1]
    for ext in ("pdf", "png"):
        p = a.outdir / f"{base}.{ext}"
        fig.savefig(p, dpi=S.DPI, bbox_inches="tight"); print("wrote", p.resolve())
    plt.close(fig)

    src = j.reset_index().rename(columns={
        "x": f"log2FC_{E_COMP}", "y": f"log2FC_{EMH_COMP}", "m": f"log2FC_{M_COMP}",
        "sig_x": f"{a.sig_col}_{E_COMP}", "sig_y": f"{a.sig_col}_{EMH_COMP}",
        "sig_m": f"{a.sig_col}_{M_COMP}"})
    src["ethanol_class"] = np.where(
        (j["sig_x"] < a.sig_thresh) & (j["x"] > 0), "UP with ethanol",
        np.where((j["sig_x"] < a.sig_thresh) & (j["x"] < 0), "DOWN with ethanol",
                 "not significant"))
    p = a.outdir / f"{base}.csv"
    src.to_csv(p, index=False); print("wrote", p.resolve())
    pd.DataFrame([
        dict(panel="A", y_axis=EMH_COMP, slope=sA, null_slope=NULL_SLOPE,
             n_genes=len(j), n_up=nup, n_down=ndn, sig_col=a.sig_col,
             sig_thresh=a.sig_thresh, n_expected_by_chance=exp),
        dict(panel="B", y_axis=M_COMP, slope=sB, null_slope=NULL_SLOPE,
             n_genes=len(j), n_up=nup, n_down=ndn, sig_col=a.sig_col,
             sig_thresh=a.sig_thresh, n_expected_by_chance=exp),
    ]).to_csv(a.outdir / f"{base}_stats.csv", index=False)
    print("wrote", (a.outdir / f"{base}_stats.csv").resolve())


if __name__ == "__main__":
    main()
