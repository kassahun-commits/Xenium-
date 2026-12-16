# Analysis summary — MCT1i effect direction (DAC question)

**Date:** 2026-12-15 · **Project:** MCT1iDirectionV1 · **Cell type:** Neuron only · **Region:** V1

## Question

The DAC noted that under the model (alcohol-derived acetate drives alcohol-responsive
transcription), genes that go **up** with ethanol should go up **less** with MCT1i. On the
V1 cross-cell-type heat map that held — but genes that went **down** with ethanol also went
down **less** with MCT1i, which the model does not predict. Naomi asked whether
MCT1i-affected genes mostly go up or down, and how best to display it.

## Answer

**Neither — the split is not distinguishable from a coin flip.**

| contrast | n padj<0.05 | up | down | sign test |
|---|---|---|---|---|
| `EtOH_MCT1i vs EtOH_veh`, Neuron | 142 | 80 (56%) | 62 | p = 0.15 |

## Why both directions looked dampened

`build_heatmaps_crossCT.py` selects the top 50 up + top 50 down by
`EtOH_veh vs H2O_veh`, then displays `EtOH_MCT1i vs EtOH_veh`. Those two contrasts
**share the `EtOH_veh` group with opposite sign** (test group in one, reference in the
other). With independent per-group noise this forces a correlation of **r = −0.5** before
any biology; the observed value is **−0.649**. Selecting extremes in the first contrast
therefore drives the second negative for up-genes and positive for down-genes — symmetric
apparent "dampening" that occurs whether or not MCT1i does anything (regression to the
mean). Confirmed in the selected genes themselves (cell-level table):

| selected set | EtOH | E+M / EtOH | E+M / H2O |
|---|---|---|---|
| top 50 up | +1.77 | −1.64 | +0.15 |
| top 50 down | −1.75 | +1.87 | +0.12 |

The `E+M / H2O` column collapses both sets to the same value — textbook regression to the mean.

## CORRECTION (same day) — the MCT1i-alone control does NOT fail

An earlier version of this summary stated that MCT1i alone "reproduces the ethanol
signature" and that the control fails. **That was an over-read and is withdrawn.**
On shared-baseline axes the MCT1i-alone slope on ethanol is **+0.490** against a
pure-noise expectation of **+0.5** forced by the shared `H2O_veh` reference. MCT1i alone
therefore shows **no detectable effect** — which is what the model predicts. The earlier
"+0.34 / -0.27" bin values were that same shared-baseline artifact, not a real effect.

## The remaining caveat

**There are 0 ethanol-responsive genes in Neurons at padj < 0.05** (1 in Astrocytes). The
heat map's gene set comes from the cell-level Wilcoxon test, which treats cells as
replicates at n = 2 vs 2 mice. At raw p < 0.05 there are 142 ethanol genes, but ~238 are
expected by chance at that threshold, so that set is not evidence of an ethanol effect
either.

## The one defensible signal

With the top-N selection removed and all genes used, the dampening **is** asymmetric in
Neurons in the predicted direction: EtOH-up genes dampened **+0.520** vs EtOH-down genes
**+0.358** (Mann–Whitney p = 4.2e-12), ~45% more dampening of induced genes. Astrocytes are
symmetric (0.387 vs 0.373, p = 0.85) — this is Neuron-specific. It is still measured across
contrasts that share a group, so it is suggestive, not conclusive.

Independent check: selecting ethanol-responsive genes from the Mews 2019 H3K27ac bigWig data
(external, no circularity) removes the dampening entirely — Neuron p = 0.92, Astrocyte p = 0.46.


## Heat map test with independent row sets (added 2026-12-15)

Three row sets, three columns, every column vs the same control (`H2O_veh`), rows ordered
by the EtOH column. Median log2FC, EtOH column -> EtOH+MCT1i column, Neurons:

| panel | rows | selected on Xenium? | median EtOH | median EtOH+MCT1i | fades? |
|---|---|---|---|---|---|
| A  all alcohol-responsive (raw p<0.05) | 142 | **yes** | +1.26 | +0.26 | strongly |
| B  immediate-early genes | 21 | no | -1.06 | -1.26 | **no** |
| C  H3K27ac ethanol-gained, top 30 | 30 | no | -0.20 | -0.04 | **no** |

Restricting to the ethanol-UP rows only: A +1.55 -> +0.51 (fades), B +0.09 -> +0.92
(goes further up), C +0.13 -> +0.09 (flat).

**Conclusion: the dampening appears only in the panel where row selection guarantees it.**
Both independently chosen row sets show no dampening. This is the same result the earlier
independent-list test gave (p = 0.92 Neuron), now shown directly rather than as a p-value.

Secondary observation worth checking: in panel B the IEGs sit mostly **negative** in the
EtOH column, i.e. immediate-early genes went DOWN 2 h after 2 g/kg ethanol. Acute ethanol
is normally reported to induce them. Worth confirming the harvest timing and the IEG
behaviour before building any argument on this dataset's ethanol arm.

## Parameters

Heat map colour: panels A and B use the white-band map (same construction as the existing V1/V2 `whiteneg1p0to1p0` heat maps), colour saturating at ±3. **Panel C always uses the plain gradient with no white band**, scaled to its own range (±2): nothing in that set exceeds |1.87|, so a white band erases it. The two scales have separate colour bars. Two band widths are kept side by side in `current/`, tagged in the filename: `whiteneg0p5to0p5clip3p0Cplain` and `whiteneg1p0to1p0clip3p0Cplain`.

`PADJ_CUTOFF 0.05` · `ETOH_BIN_LFC 0.25` · `TOP_N_HEATMAP 50` · `SEL_LFC 0.5` · `SEL_PADJ 1e-3`
All from `scripts/mct1i_direction_style.py`. Figure text editable (`pdf.fonttype = 42`).

## Files

Inputs (read-only):
- `/Users/naomi/Desktop/10x/10 Xenium may 2026 data/analysis/current/Volcano_V1_only/WholeCell_V1_PseudobulkDE_results_2026-06-09.csv`
- `/Users/naomi/Desktop/10x/10 Xenium may 2026 data/analysis/current/PI_Master_NvsA_V1_DE_2026-05-28.csv`

Outputs — `/Users/naomi/Desktop/10x/10 Xenium may 2026 data/analysis/current/MCT1i_Direction_DAC/`:
- `current/XeniumV1_MCT1iDampening_Heatmap3Sets_EtOHvsMCT1i_Neuron_MCT1iDirectionV1_2026-12-15.pdf` (+ `.png`, `.csv`)
  — **preferred figure for the committee.** Three row sets x three columns, all vs water.
- `current/XeniumV1_MCT1iDampening_2PanelSharedBaseline_EtOHvsMCT1i_Neuron_MCT1iDirectionV1_2026-12-15.pdf` (+ `.png`, `.csv`, `_stats.csv`)
  — **preferred figure.** Naomi's design: every axis measured against `H2O_veh`, so
  y = x means MCT1i changed nothing and y = 0 means the ethanol effect is fully blocked.
  Observed slope **0.26** (panel A) vs **0.49** for MCT1i alone (panel B), against a
  shared-baseline null of 0.50. Red/blue = ethanol raw p < 0.05 (97 up, 45 down of 4,750).
- `current/XeniumV1_MCT1iDirection_3Panel_EtOHvsMCT1i_Neuron_MCT1iDirectionV1_2026-12-15.pdf` (+ `.png`)
- `current/XeniumV1_MCT1iDirection_3Panel_EtOHvsMCT1i_Neuron_MCT1iDirectionV1_2026-12-15.csv` (source data)
- `current/XeniumV1_MCT1iDirection_3Panel_EtOHvsMCT1i_Neuron_MCT1iDirectionV1_2026-12-15_stats.csv`
- `scripts/build_mct1i_direction_panels.py`, `scripts/mct1i_direction_style.py`
- `previous_versions/*_v1_draft.*` — first draft, superseded on colour/layout legibility only (numbers identical)

## Open items

- Astrocytes not plotted (Naomi asked for Neurons only); numbers are in this summary.
- A circularity-free ethanol gene set still requires either more mice or an external list.
- Deferred from the earlier session: H3K9ac bigWig list, distal/enhancer analysis, GSE122181.
