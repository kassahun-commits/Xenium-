# Planned: global contrast heat maps — Naomi's notes, 2026-12-16

**Status: BUILT 2026-12-16 at Wilcoxon padj < 0.05, Neurons.** Recorded from Naomi's notes; needs a threshold decision before building.

## Goal

Look at the global changes with MCT1i vs H2O and MCT1i+EtOH vs H2O.

## Columns (same four in every heat map)

1. `EtOH_veh    vs H2O_veh`    — EtOH vs control
2. `H2O_MCT1i   vs H2O_veh`    — MCT1i vs control
3. `EtOH_MCT1i  vs H2O_veh`    — EtOH+MCT1i vs control
4. `EtOH_MCT1i  vs EtOH_veh`   — EtOH+MCT1i vs EtOH

## Iterations (row sets)

- **(a) union** — all genes significant in any of the four contrasts
- **(b) anchored on MCT1i vs control** (column 2)
- **(c) anchored on EtOH+MCT1i vs EtOH** (column 4)

## Gene counts — which iterations are actually buildable

Neurons:

| contrast | pseudobulk padj<.05 | pseudobulk raw p<.05 | Wilcoxon padj<.05 |
|---|---|---|---|
| EtOH vs ctrl | 0 | 146 | 1812 |
| MCT1i vs ctrl | **4** | 120 | 1461 |
| E+M vs ctrl | 8 | 162 | 1598 |
| E+M vs EtOH | 143 | 566 | 1651 |
| **union** | **149** | 767 | — |

Astrocytes: union 107 at pseudobulk padj, of which 106 come from `E+M vs EtOH`.

**Consequences at pseudobulk padj<0.05:**
- (a) the union is 149 genes of which 143 (96%) come from column 4 alone, so "all
  significant across categories" is in practice just the column-4 gene list.
- (b) anchoring on MCT1i vs control gives **4 genes**. Not a heat map.
- (c) is the only one that works, at 143 rows.

So the threshold is the decision that makes or breaks this. Options:
- **pseudobulk raw p<0.05** — all three buildable (120–566 rows), but ~238 genes are
  expected by chance per contrast, and MCT1i vs ctrl (120) and EtOH vs ctrl (146) are
  both *below* that. Must be labelled as uncorrected on the figure.
- **Wilcoxon padj<0.05** — all three buildable (1.4k–1.8k rows), but pseudoreplicated
  (cells as replicates, n=2 vs 2 mice). Too many rows to label; block heat map only.

## Design cautions to carry into the build

1. **Column 4 is on a different footing from columns 1–3.** Its reference is ethanol, not
   water, so it does not mean "distance from control" like the others. On a shared colour
   scale it reads as if it does. Either separate it visually or state it in the legend.
2. **Iteration (c) recreates the original DAC artifact.** Rows picked on column 4, which
   shares `EtOH_veh` with column 1 at opposite sign, force r = -0.5 between those columns
   before any biology. Column 1 will look like a mirror image of column 4 by construction.
3. **Iteration (b) has the mirror problem in the other direction.** Columns 1, 2 and 3 all
   share `H2O_veh` as reference on the same side, forcing r = +0.5. Rows picked as large
   in column 2 will look large in columns 1 and 3 partly for free.
4. Keep the independent row sets (IEGs, H3K27ac ethanol-gained) as a control panel
   alongside, as in the existing `Heatmap3Sets` figure — they are the only row sets with
   no selection circularity.

## Reuse

`scripts/build_mct1i_heatmaps.py` already does three row sets x N columns, shared baseline,
white-band colour, per-panel colour maps and a source CSV. Extending it to four columns and
switchable row sets is the shortest path; the column list is the `COMPS` constant.

## Open decisions for Naomi

- Which significance threshold (pseudobulk padj / pseudobulk raw p / Wilcoxon padj)?
- Neurons only, or astrocytes too?
- Keep column 4 on the same figure as columns 1–3, or split it out?


---

# Built 2026-12-16 — results

Threshold chosen by Naomi: **cell-level Wilcoxon padj < 0.05**. Neurons only.
Figure: `XeniumV1_MCT1iContrasts_Heatmap4Col3Sets_AllContrasts_Neuron_<band>wilcoxon_..._2026-12-16.pdf`
(two band widths: `whiteneg0p5to0p5clip3p0`, `whiteneg1p0to1p0clip3p0`), with source CSV.

Row counts: A union 2488 · B anchored MCT1i 1461 · C anchored E+M/EtOH 1651.

## The global direction question

| panel | MCT1i vs ctrl | EtOH+MCT1i vs ctrl |
|---|---|---|
| A union (n=2488) | 61.3% up, median +0.09 | 76.2% up, median +0.17 |
| B anchored MCT1i (n=1461) | 65.2% up, median +0.20 | 74.0% up, median +0.16 |
| C anchored E+M/EtOH (n=1651) | 55.5% up, median +0.05 | 71.8% up, median +0.14 |

Both contrasts skew **up**, and EtOH+MCT1i vs control is the more up-skewed of the two
(72–76% up across all three row sets). Note this is the opposite of the pseudobulk result
on all genes, where the MCT1i effect was a 50/50 split — the skew here comes from selecting
on a pseudoreplicated test.

## Column correlations within each panel

| panel | r(EtOH, MCT1i) | r(EtOH, E+M/ctrl) | r(EtOH, E+M/EtOH) |
|---|---|---|---|
| null from shared group | **+0.5** | **+0.5** | **-0.5** |
| A | +0.580 | +0.152 | -0.757 |
| B | +0.739 | +0.336 | -0.766 |
| C | +0.553 | -0.035 | -0.823 |

Reading: the `E+M / EtOH` column runs -0.76 to -0.82 against the EtOH column, well past the
-0.5 the shared `EtOH_veh` group forces. In panel C, where rows were chosen on that very
column, it reaches -0.823 — selection on top of the shared group. That column is the visible
mirror image of column 1 in the figure, and it is the artifact the DAC flagged, now drawn
explicitly rather than hidden.

`r(EtOH, MCT1i)` sits at or above its +0.5 null in every panel, so MCT1i-alone tracking
ethanol is still not separable from the shared-baseline effect at this threshold.

## Caveat carried on the figure

Rows come from a test that treats cells as replicates at n = 2 vs 2 mice, so counts in the
thousands reflect inflated significance; the same contrasts give 0-143 genes at pseudobulk
padj. Panels B and C select rows on a column displayed in the same panel, so that column is
not independent evidence.

## Closed

- **Astrocytes: not wanted.** Naomi confirmed neurons only on 2026-12-16. Astrocyte counts
  remain in the table above if that changes.

## Still open

- Whether to show column 4 at all, given it is the artifact column.


---

# Rebuilt 2026-12-16 — house rule applied

Naomi questioned the row counts: MCT1i vs control gave 1,461 significant genes at
Wilcoxon padj < 0.05, which is 29% of the 5,104-gene panel. Cause: that contrast compares
**13,767 cells vs 11,716 cells but only 2 mice vs 2 mice**, so the test's effective n is the
cell count. Among those 1,461, median |log2FC| was 0.341 and 69% were under 0.5; `Rbbp4`
changed 4% at padj = 1e-4. The same contrast gives **4** genes at pseudobulk padj.

Rows now require **padj < 1e-3 AND |log2FC| >= 0.5** — the thresholds
`build_heatmaps_crossCT.py` already uses, so this matches the existing V1/V2 heat maps.
Both thresholds now live in `scripts/mct1i_direction_style.py` as `WILCOX_PADJ` /
`WILCOX_LFC`. Previous version retired to `previous_versions/*_v1_padjOnlyNoLfcFloor.*`.

Row counts: A union **1010** (was 2488) · B MCT1i-anchored **359** (was 1461) ·
C E+M-anchored **631** (was 1651).

| panel | MCT1i vs ctrl | E+M vs ctrl | r(EtOH,MCT1i) | r(EtOH,E+M/ctrl) | r(EtOH,E+M/EtOH) |
|---|---|---|---|---|---|
| A (n=1010) | 59% up, +0.16 | 69% up, +0.19 | +0.598 | +0.133 | -0.786 |
| B (n=359) | 58% up, +0.55 | 69% up, +0.22 | +0.765 | +0.377 | -0.744 |
| C (n=631) | 48% up, -0.05 | 64% up, +0.13 | +0.550 | -0.124 | -0.857 |

Nulls forced by the shared group: +0.5, +0.5, -0.5 respectively.
