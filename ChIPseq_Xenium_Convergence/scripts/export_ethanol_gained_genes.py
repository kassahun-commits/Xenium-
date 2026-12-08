#!/usr/bin/env python3
"""Export the genes that gain or lose a histone-acetylation peak at their TSS after ethanol.

IMPORTANT about what this is and is not
---------------------------------------
GSE122186 deposits PEAK CALLS PER CONDITION (one merged track per
mark x genotype x treatment), not a differential-binding table. There are no
replicates in the deposited files. So "gained with ethanol" here means:

    a peak overlaps the TSS window in <geno>.EtOH and does NOT in <geno>.Untreated

That is a presence/absence transition, not a statistical test. A gene can appear in
this list because its peak genuinely appeared, or because it sat just either side of
the FDR 0.001 calling threshold in the two tracks. Treat the list as candidates.

Because the four conditions were peak-called independently and differ in peak count
by up to 40%, the `dm` (depth-matched) columns are the default: each condition is
truncated to the minimum peak count for its mark, by score.

All paths from the command line.
"""
import argparse, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convergence_style as S

MARKS = ["H3K27ac", "H3K9ac"]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--acetyl-matrix", required=True)
    p.add_argument("--panel", required=True, help="Xenium panel gene list, for flagging")
    p.add_argument("--mode", default="dm", choices=["dm", "raw"])
    p.add_argument("--outdir", required=True)
    p.add_argument("--date", required=True)
    a = p.parse_args()

    d = pd.read_csv(a.acetyl_matrix)
    panel = {g.strip() for g in open(a.panel) if g.strip()}
    rows = []
    for mark in MARKS:
        c = lambda g, t: d[f"{mark}_{g}_{t}_{a.mode}"].astype(bool)
        wt_gain = c("WT", "EtOH") & ~c("WT", "Untreated")
        wt_lose = c("WT", "Untreated") & ~c("WT", "EtOH")
        kd_gain = c("KD", "EtOH") & ~c("KD", "Untreated")
        for lab, m in [("gained_with_EtOH_in_WT", wt_gain),
                       ("lost_with_EtOH_in_WT", wt_lose)]:
            sub = d[m]
            rows.append(pd.DataFrame({
                "gene": sub.gene, "mark": mark, "direction": lab,
                "ACSS2_status": (
                    pd.Series(["ACSS2_dependent"] * len(sub), index=sub.index)
                    .where(~kd_gain[m].to_numpy(), "ACSS2_independent")
                    if lab == "gained_with_EtOH_in_WT" else "n/a"),
                "also_gained_in_ACSS2_KD": kd_gain[m].to_numpy(),
                "on_xenium_panel": sub.gene.isin(panel).to_numpy(),
                "peak_score_WT_Untreated": sub[f"{mark}_WT_Untreated_score"].to_numpy(),
                "peak_score_WT_EtOH": sub[f"{mark}_WT_EtOH_score"].to_numpy(),
                "peak_score_KD_Untreated": sub[f"{mark}_KD_Untreated_score"].to_numpy(),
                "peak_score_KD_EtOH": sub[f"{mark}_KD_EtOH_score"].to_numpy(),
                "chrom": sub.chrom.to_numpy(), "n_tss": sub.n_tss.to_numpy()}))
    out = pd.concat(rows).sort_values(["mark", "direction", "gene"])
    f = os.path.join(a.outdir,
        f"GSE122186_EtOHResponsiveAcetylationGenes_TSS2000_{a.mode}_{S.PROJECT}_{a.date}.csv")
    out.to_csv(f, index=False)

    print(f"mode = {a.mode}   (depth-matched peak calls)" if a.mode == "dm" else f"mode = {a.mode}")
    for mark in MARKS:
        print(f"\n### {mark}")
        for lab in ["gained_with_EtOH_in_WT", "lost_with_EtOH_in_WT"]:
            s = out[(out.mark == mark) & (out.direction == lab)]
            print(f"  {lab:<26} {len(s):>5} genes   ({s.on_xenium_panel.sum()} on the Xenium panel)")
            if lab.startswith("gained"):
                for st in ["ACSS2_dependent", "ACSS2_independent"]:
                    t = s[s.ACSS2_status == st]
                    print(f"      {st:<22} {len(t):>5}   ({t.on_xenium_panel.sum()} on panel)")
    print(f"\nwrote {f}")


if __name__ == "__main__":
    main()
