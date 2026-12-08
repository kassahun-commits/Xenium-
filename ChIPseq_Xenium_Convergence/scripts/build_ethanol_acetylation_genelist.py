#!/usr/bin/env python3
"""Rank genes by ethanol-induced H3K27ac/H3K9ac gain, and split by ACSS2 dependence.

Input is the TSS signal table from extract_bigwig_tss_signal.py (RPM-normalised,
input-subtracted bigWig coverage, median-centred, signal-filtered).

Definitions
-----------
EtOH_gained          EtOH_effect_WT at or above the --gain-percentile of filtered genes
ACSS2_dependent      an EtOH_gained gene whose gain is largely absent in ACSS2-KD:
                       EtOH_effect_KD < --kd-fraction * EtOH_effect_WT
ACSS2_independent    an EtOH_gained gene whose gain survives the knockdown

There is no n and no p-value on the acetylation side: the deposited tracks are pooled
across the 3 replicates, one per condition. This is a ranking, not a test. The
percentile cutoff is a convention, not a significance threshold.

All paths from the command line.
"""
import argparse, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from convergence_style import PROJECT


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--signal-table", required=True)
    p.add_argument("--mark", default="H3K27ac")
    p.add_argument("--gain-percentile", type=float, default=90.0)
    p.add_argument("--kd-fraction", type=float, default=0.5)
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    return p.parse_args()


def main():
    a = parse_args()
    d = pd.read_csv(a.signal_table)
    d = d[d.passes_signal_filter].copy()
    thr = np.percentile(d.EtOH_effect_WT, a.gain_percentile)
    d["EtOH_rank_pct"] = d.EtOH_effect_WT.rank(pct=True) * 100
    gained = d.EtOH_effect_WT >= thr
    dep = gained & (d.EtOH_effect_KD < a.kd_fraction * d.EtOH_effect_WT)
    d["set"] = np.where(dep, "ACSS2_dependent",
               np.where(gained, "ACSS2_independent", "not_EtOH_gained"))

    print(f"{len(d)} genes pass the signal filter")
    print(f"EtOH-gain cutoff = {a.gain_percentile}th percentile "
          f"= EtOH_effect_WT >= {thr:.4f}")
    print(f"  EtOH_gained         {int(gained.sum()):>5}")
    print(f"    ACSS2_dependent   {int(dep.sum()):>5}   "
          f"(KD gain < {a.kd_fraction:g}x the WT gain)")
    print(f"    ACSS2_independent {int((gained & ~dep).sum()):>5}")
    if "on_xenium_panel" in d:
        print(f"  on the Xenium panel: gained {int((gained & d.on_xenium_panel).sum())}, "
              f"dependent {int((dep & d.on_xenium_panel).sum())}")

    cols = ["gene", "chrom", "tss", "set", "EtOH_rank_pct",
            "WT.Untreated_norm", "WT.EtOH_norm", "KD.Untreated_norm", "KD.EtOH_norm",
            "EtOH_effect_WT", "EtOH_effect_KD", "ACSS2_dependence",
            "min_signal", "n_tss"]
    if "on_xenium_panel" in d:
        cols.append("on_xenium_panel")
    out = d.sort_values("EtOH_effect_WT", ascending=False)[cols]
    f = os.path.join(a.outdir,
        f"GSE122186_{a.mark}_EtOHGainedGenes_ranked_{PROJECT}_{a.date}.csv")
    out.to_csv(f, index=False)
    print(f"\nwrote {f}")

    g = out[out.set != "not_EtOH_gained"]
    print(f"\n--- top 40 EtOH-gained genes ({a.mark}) ---")
    print(f"{'gene':<15}{'WT.Untr':>9}{'WT.EtOH':>9}{'gain':>8}{'KD gain':>9}  "
          f"{'ACSS2 status':<19}panel")
    for _, r in g.head(40).iterrows():
        print(f"{r.gene:<15}{r['WT.Untreated_norm']:>9.3f}{r['WT.EtOH_norm']:>9.3f}"
              f"{r.EtOH_effect_WT:>8.3f}{r.EtOH_effect_KD:>9.3f}  "
              f"{r.set:<19}{'yes' if r.get('on_xenium_panel') else ''}")


if __name__ == "__main__":
    main()
