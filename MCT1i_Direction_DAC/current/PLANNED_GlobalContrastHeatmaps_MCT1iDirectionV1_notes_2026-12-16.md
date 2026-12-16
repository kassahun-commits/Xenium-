# Planned: global contrast heat maps — Naomi's notes, 2026-12-16

**Status: not started.** Recorded from Naomi's notes; needs a threshold decision before building.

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
