# Notebook summary — MCT1i direction / DAC question

**Dates:** 2026-12-15 to 2026-12-16 · **Project:** MCT1iDirectionV1 · **Cell type:** Neuron · **Region:** V1
Companion to `ANALYSIS_SUMMARY_MCT1iDirectionV1_2026-12-15.md` (technical) and
`PLANNED_GlobalContrastHeatmaps_MCT1iDirectionV1_notes_2026-12-16.md` (the four-column build).

## Where this started

At a DAC meeting the committee put the model as: alcohol-derived acetate increases
alcohol-responsive gene expression, so genes that go UP with ethanol should go up LESS with
MCT1i. On a V1 cross-cell-type heat map that held — but genes that went DOWN with ethanol
also went down LESS with MCT1i, which the model does not predict. Naomi asked whether
MCT1i-affected genes mostly go up or down, and how best to display it.

## What the question turned out to be

The V1 heat map (`build_heatmaps_crossCT.py`) selects the top 50 up + top 50 down by
`EtOH_veh vs H2O_veh` from the **cell-level Wilcoxon** table, then displays
`EtOH_MCT1i vs EtOH_veh`. Those two contrasts share the `EtOH_veh` group with opposite
sign, which forces r = -0.5 before any biology. Selecting extremes in the first therefore
dampens both directions in the second whether or not MCT1i does anything.

Direct answer to the direction question (pseudobulk, Neurons): **80 up / 62 down, sign test
p = 0.15** — not distinguishable from a coin flip.

## Decisions Naomi made, and why

| decision | choice | reasoning |
|---|---|---|
| y-axis for the scatter | `EtOH_MCT1i vs H2O_veh`, not vs `EtOH_veh` | her proposal; puts both axes on the same baseline so y=x means "no effect" and y=0 means "fully blocked" |
| figure type | heat map, not scatter or volcano | two scatter iterations did not communicate; a volcano would show two empty plots since nothing clears padj |
| row sets | add IEG and H3K27ac sets | chosen independently of the Xenium data, so no selection circularity |
| colour scale | white band, clip +/-3 | matches the existing V1/V2 `whiteneg1p0to1p0` house style |
| band width | keep BOTH +/-0.5 and +/-1.0 | +/-1 left half the cells white; both kept side by side, tagged in the filename |
| panel C colour | plain gradient, own scale | nothing in that set exceeds 1.87, so a white band erased it |
| threshold for the 4-column figure | cell-level Wilcoxon padj < 0.05 | the only threshold at which all three row sets exist; at pseudobulk padj the MCT1i anchor has 4 genes |
| cell types | Neurons only | confirmed 2026-12-16 |

## Record of analyses

1. **Shared-group diagnosis.** Reproduced the heat map's selection; top-50 up went
   EtOH +1.77 -> E+M/EtOH -1.64, top-50 down -1.75 -> +1.87, and both collapsed to ~+0.13
   in `E+M vs H2O`. Genome-wide r = -0.649 against a -0.5 null.
2. **Direction.** 80 up / 62 down (Neuron), 60 / 45 (Astrocyte); neither significant.
3. **Asymmetry, selection-free.** Using all genes, EtOH-up dampened +0.520 vs EtOH-down
   +0.358, MWU p = 4.2e-12 in Neurons; Astrocytes symmetric (p = 0.85).
4. **Independent row sets.** IEG and H3K27ac panels show **no** fade (medians -1.06 ->
   -1.26 and -0.20 -> -0.04). The fade appears only where row selection guarantees it.
5. **Wilcoxon check on those sets.** 16/21 IEGs and 12/30 H3K27ac genes "significant" vs
   control — but MCT1i alone scores MORE significant IEGs (19/21) than ethanol (16/21),
   which is the tell that the test is reporting between-mouse variation.
6. **Four-column heat maps.** Union 2488 / MCT1i-anchored 1461 / E+M-anchored 1651 rows.
   MCT1i vs control 55-65% up; EtOH+MCT1i vs control 72-76% up. The `E+M/EtOH` column runs
   r = -0.76 to -0.82 against the EtOH column, reaching -0.823 where rows were selected on it.

## Two corrections made during the session

- I claimed the MCT1i-alone control "reproduces the ethanol signature" and therefore failed.
  **Withdrawn.** Its slope on ethanol is +0.490 against a shared-baseline null of +0.5, i.e.
  no detectable effect — which is what the model predicts. The earlier +0.34 / -0.27 bin
  values were that same artifact.
- A colour-bar label was reporting a stale clip value regardless of the actual setting; fixed.

## Open items

- **Possible tissue-composition confound in MCT1i vs control (raised 2026-12-16, not
  investigated — Naomi deferred).** The top 100 genes for that contrast are led by
  `Chrnb4` (+5.18), `Slc5a7`, `Tac2`, `Pou4f1`, `Nhlh2`, `Cbln1` — a medial habenula
  signature — plus regional patterning genes `Zic1`/`Zic2`/`Zic4`, `Tfap2b`, `Foxp2`.
  These are cell-identity and regional markers, not metabolic or activity genes, which an
  MCT1 inhibitor has no obvious route to regulate at 36-fold. The simpler reading is that
  the MCT1i sections captured more habenula tissue than the control sections, i.e. a
  sectioning/registration difference presenting as a treatment effect. That would also
  explain the up-skew in the MCT1i column and why these genes fail at the mouse level
  despite large, reproducible effect sizes.
  **Check when resumed:** cell-type and subregion proportions between `H2O_MCT1i` and
  `H2O_veh`, and the spatial location of `Chrnb4`-positive cells. If confirmed, it affects
  the heat maps and the top-gene list, not just this contrast.
  List: `XeniumV1_MCT1i_vs_control_Top100DiffGenes_RankedByAbsLog2FC_Neuron_wilcoxPadj0p001Lfc0p5_MCT1iDirectionV1_2026-12-16.csv`

- **IEG direction.** `Fos`, `Arc`, `Egr1`, `Egr2`, `Bdnf`, `Npas4` all sit BELOW water at
  2 h post-gavage, consistently and in both tests. Acute ethanol is normally reported to
  induce them. This sits upstream of the MCT1i question: if ethanol is not inducing IEGs
  there is no induction for MCT1i to block. Not yet investigated.
- Per-mouse group-means figure would remove the shared-baseline problem entirely, but needs
  per-mouse pseudobulk recomputed from the Xenium object; no per-mouse count table on disk.
- Whether to show the `E+M/EtOH` column at all, given it is the artifact column.
- Deferred from the earlier ChIP session: H3K9ac bigWig list, distal/enhancer analysis at
  50 kb, GSE122181, reprocessing the 36 SRA runs for replicate-level statistics.

## Standing cautions for this dataset

- n = 2 vs 2 mice on the ethanol arm; 0 ethanol-responsive genes at pseudobulk padj < 0.05.
- At raw p < 0.05 there are 142-146 ethanol genes against ~238 expected by chance.
- The cell-level Wilcoxon treats cells as replicates; its p-values (down to 1e-304) are not
  believable as biology and should not be put on a committee figure.
- Any heat map comparing an ethanol contrast to an MCT1i contrast must either use a
  non-overlapping reference group or select rows from an external source.
