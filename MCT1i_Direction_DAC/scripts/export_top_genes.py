#!/usr/bin/env python3
"""
Export the top N differentially regulated genes for one contrast.

Ranks by |log2FC| among genes passing the house rule on the cell-level Wilcoxon
table (padj < WILCOX_PADJ and |log2FC| >= WILCOX_LFC), then attaches, for each
gene: the other three contrasts, and the matching pseudobulk (mouse-level)
result as a reality check.

The Wilcoxon treats cells as replicates with n = 2 vs 2 mice, so it is a ranking
tool here, not an inference tool. The pseudobulk columns say which genes survive
a test that respects the animal structure.

All paths come from CLI arguments; nothing is hardcoded.
"""
import argparse, sys
from datetime import date as _date
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mct1i_direction_style as S

CONTRASTS = {
    "MCT1i_vs_control":      ("H2O_MCT1i",  "H2O_veh",   "H2O_MCT1i_vs_H2O_veh"),
    "EtOH_vs_control":       ("EtOH_veh",   "H2O_veh",   "EtOH_veh_vs_H2O_veh"),
    "EtOH_MCT1i_vs_control": ("EtOH_MCT1i", "H2O_veh",   "EtOH_MCT1i_vs_H2O_veh"),
    "EtOH_MCT1i_vs_EtOH":    ("EtOH_MCT1i", "EtOH_veh",  "EtOH_MCT1i_vs_EtOH_veh"),
}


def wilcox(cl, ct, t, r):
    s = cl[(cl.subtype == ct) & (cl.test == t) & (cl.reference == r)]
    if s.empty:
        raise SystemExit(f"no cell-level rows for {ct} / {t} vs {r}")
    return s.set_index("gene")[["logfc", "padj"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--celllevel", required=True, type=Path)
    ap.add_argument("--pseudobulk", required=True, type=Path)
    ap.add_argument("--contrast", default="MCT1i_vs_control", choices=list(CONTRASTS))
    ap.add_argument("--celltype", default=S.CELLTYPE)
    ap.add_argument("--top-n", type=int, default=100)
    ap.add_argument("--sig-thresh", type=float, default=S.WILCOX_PADJ)
    ap.add_argument("--lfc-thresh", type=float, default=S.WILCOX_LFC)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--date", default=_date.today().isoformat())
    a = ap.parse_args()

    S.CELLTYPE = a.celltype
    a.outdir.mkdir(parents=True, exist_ok=True)
    cl = pd.read_csv(a.celllevel)
    pb = pd.read_csv(a.pseudobulk)
    t, r, pb_comp = CONTRASTS[a.contrast]

    main_w = wilcox(cl, a.celltype, t, r)
    passing = main_w[(main_w.padj < a.sig_thresh) &
                     (main_w.logfc.abs() >= a.lfc_thresh)]
    top = passing.reindex(passing.logfc.abs().sort_values(ascending=False).index)
    top = top.head(a.top_n)

    out = pd.DataFrame({
        "rank": range(1, len(top) + 1),
        "gene": top.index,
        "direction": ["up" if v > 0 else "down" for v in top.logfc],
        "wilcoxon_log2FC": top.logfc.to_numpy(),
        "wilcoxon_padj": top.padj.to_numpy(),
    })
    # the other three contrasts, cell-level, for context
    for name, (tt, rr, _) in CONTRASTS.items():
        if name == a.contrast:
            continue
        w = wilcox(cl, a.celltype, tt, rr).reindex(top.index)
        out[f"log2FC_{name}"] = w.logfc.to_numpy()
    # pseudobulk reality check on the main contrast
    p = pb[(pb.celltype == a.celltype) & (pb.comparison == pb_comp)].set_index("gene")
    p = p.reindex(top.index)
    out["pseudobulk_log2FC"] = p["log2FoldChange"].to_numpy()
    out["pseudobulk_padj"] = p["padj"].to_numpy()
    out["pseudobulk_baseMean"] = p["baseMean"].to_numpy()
    out["pseudobulk_significant"] = (p["padj"] < 0.05).to_numpy()

    tag = f"wilcoxPadj{S._num(a.sig_thresh)}Lfc{S._num(a.lfc_thresh)}"
    base = S.stamp(a.contrast, f"Top{a.top_n}DiffGenes", "RankedByAbsLog2FC",
                   a.date, extra=tag, ext="csv")
    p_out = a.outdir / base
    out.to_csv(p_out, index=False)
    print("wrote", p_out.resolve())
    print(f"  passing the house rule : {len(passing)}")
    print(f"  exported               : {len(out)}  "
          f"({(out.direction=='up').sum()} up, {(out.direction=='down').sum()} down)")
    print(f"  |log2FC| range         : {out.wilcoxon_log2FC.abs().min():.2f} "
          f"to {out.wilcoxon_log2FC.abs().max():.2f}")
    n = int(out.pseudobulk_significant.sum())
    print(f"  also significant at pseudobulk padj<0.05 : {n}/{len(out)}")


if __name__ == "__main__":
    main()
