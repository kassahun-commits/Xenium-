#!/usr/bin/env python3
"""Build a gene x condition histone-acetylation presence matrix from GSE122186 peaks.

Reads the eight per-condition peak BEDs deposited for Mews et al. 2019
(H3K9ac / H3K27ac x {WT,KD} x {Untreated,EtOH}, mouse hippocampus), maps peaks to
TSS windows of the Xenium panel genes, and writes a tidy matrix.

The deposited BEDs are MERGED per condition (no replicates), and the four
conditions were peak-called independently, so raw peak counts differ by up to 40%
between conditions. Presence/absence on the raw sets is therefore confounded by
calling sensitivity. This script emits BOTH the raw calls and a depth-matched
version in which each condition is truncated to its top-N peaks by score, N being
the minimum peak count across the four conditions of that mark. Use the
depth-matched columns for inference; the raw columns are for QC only.

All paths come from the command line. No hardcoded paths.
"""
import argparse
import gzip
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from convergence_style import MAIN_CHROMS, TSS_WINDOW, PROJECT  # noqa: E402

MARKS = ["H3K27ac", "H3K9ac"]
GENOS = ["WT", "KD"]
TREATS = ["Untreated", "EtOH"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--peaks-dir", required=True, help="dir holding GSE122186_*_peaks.FDR_0.001.bed.gz")
    p.add_argument("--refgene", required=True, help="UCSC mm10 refGene.txt.gz")
    p.add_argument("--panel", required=True, help="one gene symbol per line")
    p.add_argument("--outdir", required=True)
    p.add_argument("--window", type=int, default=TSS_WINDOW, help="bp either side of TSS")
    p.add_argument("--date", required=True, help="YYYY-MM-DD for output filenames")
    return p.parse_args()


def load_peaks(peaks_dir, mark, geno, treat):
    """Return DataFrame[chrom,start,end,score] for one condition."""
    fn = os.path.join(
        peaks_dir, f"GSE122186_{mark}-Input.{geno}.{treat}_peaks.FDR_0.001.bed.gz")
    if not os.path.exists(fn):
        raise FileNotFoundError(fn)
    rows = []
    with gzip.open(fn, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or not f[0].startswith("chr"):
                continue
            rows.append((f[0], int(f[1]), int(f[2]), float(f[4])))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "score"])
    return df[df.chrom.isin(MAIN_CHROMS)].reset_index(drop=True)


def load_tss(refgene, panel_genes, window):
    """Return DataFrame[gene,chrom,win_start,win_end] - one row per distinct TSS."""
    seen, rows = set(), []
    with gzip.open(refgene, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13:
                continue
            chrom, strand, tx_start, tx_end, sym = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if chrom not in MAIN_CHROMS or sym not in panel_genes:
                continue
            tss = tx_start if strand == "+" else tx_end
            key = (sym, chrom, tss)
            if key in seen:
                continue
            seen.add(key)
            rows.append((sym, chrom, max(0, tss - window), tss + window, tss, strand))
    return pd.DataFrame(rows, columns=["gene", "chrom", "win_start", "win_end", "tss", "strand"])


def overlap_flags(tss_df, peaks):
    """Boolean hit + best overlapping peak score for each TSS window.

    Peaks from MACS are non-overlapping and start-sorted within a chromosome
    (verified for all eight deposited BEDs), so end coordinates are sorted too.
    A window [ws, we) is hit iff some peak has start < we and end > ws, i.e. iff
    searchsorted(end, ws, 'right') < searchsorted(start, we, 'right').
    """
    hit = np.zeros(len(tss_df), dtype=bool)
    best = np.full(len(tss_df), np.nan)
    chrom_arr = tss_df.chrom.to_numpy()
    ws_arr = tss_df.win_start.to_numpy()
    we_arr = tss_df.win_end.to_numpy()
    for chrom, pk in peaks.groupby("chrom", sort=False):
        idx = np.flatnonzero(chrom_arr == chrom)
        if idx.size == 0:
            continue
        pk = pk.sort_values("start", kind="mergesort")
        p_start = pk.start.to_numpy()
        p_end = pk.end.to_numpy()
        p_score = pk.score.to_numpy()
        assert np.all(np.diff(p_end) >= 0), f"{chrom}: peak ends not sorted"
        lo = np.searchsorted(p_end, ws_arr[idx], side="right")
        hi = np.searchsorted(p_start, we_arr[idx], side="right")
        h = lo < hi
        hit[idx] = h
        for k in np.flatnonzero(h):
            best[idx[k]] = p_score[lo[k]:hi[k]].max()
    return hit, best


def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    panel = {g.strip() for g in open(a.panel) if g.strip()}
    print(f"panel genes: {len(panel)}")

    tss = load_tss(a.refgene, panel, a.window)
    genes_found = tss.gene.nunique()
    print(f"TSS windows: {len(tss)} across {genes_found} panel genes "
          f"({len(panel) - genes_found} panel genes absent from refGene)")

    qc, out = [], tss.copy()
    for mark in MARKS:
        peak_sets = {}
        for g in GENOS:
            for t in TREATS:
                peak_sets[(g, t)] = load_peaks(a.peaks_dir, mark, g, t)
        n_min = min(len(df) for df in peak_sets.values())
        print(f"\n{mark}: peak counts " +
              ", ".join(f"{g}.{t}={len(peak_sets[(g,t)])}" for g in GENOS for t in TREATS) +
              f"  -> depth-matched N={n_min}")
        for (g, t), df in peak_sets.items():
            raw_hit, raw_score = overlap_flags(tss, df)
            dm = df.nlargest(n_min, "score")
            dm_hit, _ = overlap_flags(tss, dm)
            out[f"{mark}_{g}_{t}_raw"] = raw_hit
            out[f"{mark}_{g}_{t}_dm"] = dm_hit
            out[f"{mark}_{g}_{t}_score"] = raw_score
            qc.append(dict(mark=mark, genotype=g, treatment=t, n_peaks=len(df),
                           n_depth_matched=n_min, score_cutoff_dm=float(dm.score.min()),
                           tss_windows_hit_raw=int(raw_hit.sum()),
                           tss_windows_hit_dm=int(dm_hit.sum())))

    # collapse multi-TSS genes: a gene is "marked" if ANY of its TSS windows is hit
    flag_cols = [c for c in out.columns if c.endswith(("_raw", "_dm"))]
    score_cols = [c for c in out.columns if c.endswith("_score")]
    gene_mat = out.groupby("gene").agg(
        {**{c: "max" for c in flag_cols}, **{c: "max" for c in score_cols},
         "chrom": "first"}).reset_index()
    for c in flag_cols:
        gene_mat[c] = gene_mat[c].astype(bool)
    gene_mat["n_tss"] = out.groupby("gene").size().reindex(gene_mat.gene).to_numpy()

    base = f"GSE122186_AcetylationMatrix_TSS{a.window}_PanelGenes_{PROJECT}_{a.date}"
    f_mat = os.path.join(a.outdir, base + ".csv")
    f_qc = os.path.join(a.outdir, base + "_peakQC.csv")
    gene_mat.to_csv(f_mat, index=False)
    pd.DataFrame(qc).to_csv(f_qc, index=False)
    print(f"\nwrote {f_mat}  ({len(gene_mat)} genes x {len(flag_cols)} flags)")
    print(f"wrote {f_qc}")


if __name__ == "__main__":
    main()
