#!/usr/bin/env python3
"""Quantify H3K27ac/H3K9ac signal at gene TSS windows from the GSE122186 bigWig tracks.

Why bigWigs and not the deposited peak BEDs
-------------------------------------------
The peak BEDs cannot rank genes. Presence/absence is saturated (15,245 genes carry a
TSS peak in both WT conditions; the 508 that "gain" one sit at the 2nd percentile of
peak strength and include no plasticity gene), and the BED score column is
-log10(q-value) - a confidence measure that scales with read depth, not an amount of
acetylation.

The bigWigs are what the authors built their figures from. Per the GEO submission:
"tags were pooled across replicates and tracks were generated using BEDtools
genomeCoverageBed -bg, then the resulting bedGraphs were adjusted for library size by
multiplying tag counts by the RPM coefficient and subtracting a similarly adjusted
input track". So values are RPM-normalised, input-subtracted coverage - and can be
negative where input exceeds ChIP.

Multi-TSS genes: the TSS with the highest signal in the reference condition is chosen,
and all four conditions are then read at that same window, so the 2x2 is internally
consistent per gene.

IMPORTANT: tracks are pooled across replicates - one per condition. There is no n and
no p-value on the acetylation side. Output is a ranking, not a statistical test.

All paths from the command line.
"""
import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd
import pyBigWig

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from convergence_style import MAIN_CHROMS, TSS_WINDOW, PROJECT  # noqa: E402

CONDS = ["WT.Untreated", "WT.EtOH", "KD.Untreated", "KD.EtOH"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bigwig-dir", required=True)
    p.add_argument("--mark", default="H3K27ac")
    p.add_argument("--prefix", default="GSE122186_07232018_",
                   help="filename prefix before <mark>.<cond>.bw")
    p.add_argument("--refgene", required=True)
    p.add_argument("--genes", required=True, help="one gene symbol per line")
    p.add_argument("--panel", help="Xenium panel list, for an on_panel flag")
    p.add_argument("--window", type=int, default=TSS_WINDOW)
    p.add_argument("--reference-cond", default="WT.Untreated",
                   help="condition used to pick the TSS for multi-TSS genes")
    p.add_argument("--normalise", default="median",
                   choices=["none", "median"],
                   help="median: subtract each track's genome-wide median TSS signal "
                        "before taking differences, so a global offset between tracks "
                        "does not masquerade as an ethanol effect")
    p.add_argument("--min-signal", type=float, default=0.05,
                   help="require every condition to reach this mean signal at the TSS "
                        "(default 0.05). Tracks are input-SUBTRACTED, so repeat and "
                        "zinc-finger regions where input swamps ChIP go strongly "
                        "negative (down to -115) and their differences dominate any "
                        "ranking. Filtering on the per-gene minimum removes them.")
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    return p.parse_args()


def load_tss(refgene, wanted, window):
    seen, rows = set(), []
    with gzip.open(refgene, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13:
                continue
            chrom, strand, tx_start, tx_end, sym = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if chrom not in MAIN_CHROMS or sym not in wanted:
                continue
            tss = tx_start if strand == "+" else tx_end
            if (sym, chrom, tss) in seen:
                continue
            seen.add((sym, chrom, tss))
            rows.append((sym, chrom, strand, tss, max(0, tss - window), tss + window))
    return pd.DataFrame(rows, columns=["gene", "chrom", "strand", "tss",
                                       "win_start", "win_end"])


def read_signal(bw, tss_df):
    out = np.full(len(tss_df), np.nan)
    chroms = bw.chroms()
    for i, (c, s, e) in enumerate(zip(tss_df.chrom, tss_df.win_start, tss_df.win_end)):
        if c not in chroms:
            continue
        e = min(e, chroms[c])
        if e <= s:
            continue
        try:
            v = bw.stats(c, int(s), int(e), type="mean")[0]
        except RuntimeError:
            v = None
        if v is not None:
            out[i] = v
    return out


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    wanted = {g.strip() for g in open(a.genes) if g.strip()}
    panel = ({g.strip() for g in open(a.panel) if g.strip()} if a.panel else set())
    tss = load_tss(a.refgene, wanted, a.window)
    print(f"{len(wanted)} requested genes -> {len(tss)} TSS windows "
          f"across {tss.gene.nunique()} genes")

    sig = {}
    for cond in CONDS:
        fn = os.path.join(a.bigwig_dir, f"{a.prefix}{a.mark}.{cond}.bw")
        if not os.path.exists(fn):
            raise FileNotFoundError(fn)
        bw = pyBigWig.open(fn)
        ex = next(iter(bw.chroms()))
        if not ex.startswith("chr"):
            bw.close()
            raise SystemExit(f"{fn}: chrom names look like '{ex}', expected 'chr...'")
        sig[cond] = read_signal(bw, tss)
        bw.close()
        v = sig[cond]
        print(f"  {cond:<14} read {np.isfinite(v).sum():>6}/{len(v)} windows   "
              f"median={np.nanmedian(v):8.3f}  IQR=[{np.nanpercentile(v,25):.3f}, "
              f"{np.nanpercentile(v,75):.3f}]  min={np.nanmin(v):.2f} max={np.nanmax(v):.2f}")
        tss[cond] = v

    # one row per gene: the TSS with the strongest signal in the reference condition
    ref = a.reference_cond
    tss["_rank"] = tss.groupby("gene")[ref].rank(ascending=False, method="first")
    best = tss[tss._rank == 1].drop(columns="_rank").copy()
    nan_ref = best[ref].isna()
    if nan_ref.any():   # genes with no data in the reference: fall back to first TSS
        print(f"  {nan_ref.sum()} genes have no {ref} signal; kept their first TSS")
    best["n_tss"] = tss.groupby("gene").size().reindex(best.gene).to_numpy()

    offs = {c: 0.0 for c in CONDS}
    if a.normalise == "median":
        offs = {c: float(np.nanmedian(best[c])) for c in CONDS}
        print("\nmedian-centring offsets: " +
              ", ".join(f"{c}={offs[c]:+.3f}" for c in CONDS))
    for c in CONDS:
        best[c + "_norm"] = best[c] - offs[c]

    best["EtOH_effect_WT"] = best["WT.EtOH_norm"] - best["WT.Untreated_norm"]
    best["EtOH_effect_KD"] = best["KD.EtOH_norm"] - best["KD.Untreated_norm"]
    best["ACSS2_dependence"] = best["EtOH_effect_WT"] - best["EtOH_effect_KD"]
    if panel:
        best["on_xenium_panel"] = best.gene.isin(panel)

    mn = best[CONDS].min(axis=1)
    best["min_signal"] = mn
    best["passes_signal_filter"] = mn >= a.min_signal
    n_drop = int((~best.passes_signal_filter).sum())
    print(f"\nsignal filter (min across conditions >= {a.min_signal}): "
          f"{int(best.passes_signal_filter.sum())} genes pass, {n_drop} fail")
    worst = best.nsmallest(3, "min_signal")[["gene", "min_signal"]].values.tolist()
    print(f"  most input-dominated windows dropped: {worst}")

    best = best.sort_values("EtOH_effect_WT", ascending=False)
    f = os.path.join(
        a.outdir,
        f"GSE122186_{a.mark}_TSSsignal_win{a.window}_{a.normalise}norm_{PROJECT}_{a.date}.csv")
    best.to_csv(f, index=False)
    print(f"\nwrote {f}   ({len(best)} genes)")
    ok = best.passes_signal_filter
    print(f"\nEtOH effect in WT, genes passing the filter ({ok.sum()}):")
    print(best.loc[ok, ["EtOH_effect_WT", "EtOH_effect_KD", "ACSS2_dependence"]]
          .describe().to_string())
    print("\nPositive control - activity-regulated genes, percentile of EtOH_effect_WT")
    pct = best.loc[ok, "EtOH_effect_WT"].rank(pct=True) * 100
    pct.index = best.loc[ok, "gene"]
    for g in ["Fosb", "Junb", "Dusp1", "Arc", "Nr4a1", "Egr1", "Fos", "Npas4", "Bdnf"]:
        print(f"  {g:<8}{pct[g]:>6.1f}%" if g in pct.index else f"  {g:<8} filtered out")


if __name__ == "__main__":
    main()
