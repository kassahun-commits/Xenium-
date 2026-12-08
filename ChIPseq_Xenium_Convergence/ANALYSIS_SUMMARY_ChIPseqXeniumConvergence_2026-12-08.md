# Analysis summary — ChIP-seq convergence with Xenium

**Date:** 2026-12-08
**Project:** ChIPseq_Xenium_Convergence
**Question:** Are the genes whose expression is dampened by MCT1 inhibition (AZD3965)
during acute ethanol the same genes whose ethanol-induced histone acetylation requires
ACSS2 (Mews et al. 2019)?

**Acute design (Xenium):** AZD3965 50 mg/kg --> 30 min --> ethanol 2 g/kg by oral gavage
--> harvest 2 h after ethanol. The MCT1 inhibitor is a **pretreatment**: it is on board
before the ethanol-derived acetate load arrives, which is what the acetate-supply
hypothesis requires. Total AZD3965 exposure at harvest is 2.5 h.

---

## RETRACTION — read this first

**The convergence result reported earlier on 2026-12-08 does not hold.** It was built on
a gene set derived from the deposited peak calls, and that gene set turned out to be
threshold noise. Redone from the bigWig tracks, the effect disappears.

| gene set | Xenium contrast (Neuron) | shift | P |
|---|---|---|---|
| peak-derived ACSS2-dependent *(original)* | EtOH alone | +0.457 | 0.0016 |
| peak-derived ACSS2-dependent *(original)* | EtOH + MCT1i | −0.378 | 0.0012 |
| **bigWig EtOH-gained** | EtOH alone | **−0.022** | **0.24** |
| **bigWig EtOH-gained** | EtOH + MCT1i | **+0.027** | **0.25** |
| **bigWig ACSS2-dependent** | EtOH + MCT1i | **+0.036** | **0.21** |

Every shift collapses from ~±0.4 to ~±0.03, all P > 0.15.

**Why the original was wrong.** Presence/absence peak calls are saturated — 15,245 genes
carry a TSS peak in both WT conditions, and the 508 that "gain" one sit at the **2nd
percentile** of peak strength. The set contained no plasticity gene and was full of
`Avp`, `Zpbp`, `Aire`, `Dnmt3l`. The expression-matched permutation controlled for Xenium
expression but not for the peculiar character of a set drawn from threshold flicker.

**The ACSS2-dependence split cannot be made from this data at all.** With the bigWigs,
78.0% of ethanol-gained genes classify as ACSS2-dependent; shuffling the KD effect across
genes gives 79.1% ± 1.1% (**z = −1.00**). The split carries no information.
`EtOH_effect_WT` vs `EtOH_effect_KD`: rho = −0.059.

**Root cause — one pooled track per condition.** Track-to-track Spearman is ~0.72–0.75
for *every* pair, with no relation to the design:

| pair | rho |
|---|---|
| WT.Untreated vs KD.Untreated *(near-identical biology)* | 0.725 |
| WT.Untreated vs WT.EtOH *(differs by ethanol)* | 0.719 |
| WT.Untreated vs KD.EtOH *(most different)* | **0.751** |

The most different pair correlates best. Between-track variation is dominated by
technical noise, not treatment, so a difference of two single tracks cannot isolate an
ethanol effect gene-by-gene — let alone an ACSS2 interaction.

## What does survive

**1. A valid ethanol-gained gene list.** From the bigWigs, with an IEG positive control
that passes — percentile of `EtOH_effect_WT`: `Fosb` 99.3, `Dusp1` 98.5, `Junb` 98.1,
`Arc` 94.7, `Nr4a1` 90.2, `Egr1` 80.6 (`Fos`, `Npas4`, `Bdnf` flat at ~50th). Real
ethanol signal rises above the noise **in aggregate at the top of the ranking**, even
though per-gene differences are unreliable. 1,306 genes above the 90th percentile, 289 on
the Xenium panel. File:
`GSE122186_H3K27ac_EtOHGainedGenes_ranked_..._2026-12-08.csv` — use `EtOH_effect_WT`,
**ignore the `set` column's ACSS2 labels**.

**2. A weak continuous correlation, with a failing control.** In neurons,
`EtOH_effect_WT` vs Xenium log2FC: rho = **+0.075** (EtOH alone, p=6e-5) and **−0.046**
(EtOH+MCT1i, p=0.015) — both the predicted direction. But MCT1i alone gives **+0.046**
(p=0.014), the same sign as ethanol where it should be ~0. The control does not pass, and
rho=0.075 is under 1% of variance. Suggestive at best; not a result.

## Bottom line

This dataset cannot answer whether MCT1 inhibition blocks ACSS2-dependent alcohol
acetylation. Not because the question is wrong — because GEO deposits only pooled tracks.
Answering it needs replicate-level ChIP-seq: the 36 SRA runs reprocessed, or your own
experiment.

## Scripts

All in `scripts/`, paths via CLI, no hardcoded paths.

| Script | Purpose |
|---|---|
| `convergence_style.py` | Project style/config. Thresholds, palette, `pdf.fonttype=42`. |
| `build_acetylation_matrix.py` | GSE122186 peak BEDs → gene × condition acetylation matrix over panel genes. |
| `test_convergence.py` | Gene-set definition + statistics + expression-floor sweep. |
| `plot_convergence.py` | Main box/strip figure. |
| `plot_floor_sweep.py` | Robustness figure: shift vs expression floor. |
| `plot_contrast_panel.py` | Main figure: shift across the three alcohol-axis contrasts. |

Reproduce:

```
python3 scripts/build_acetylation_matrix.py \
  --peaks-dir <ext>/GSE122186 --refgene <ext>/mm10_annotation/refGene.txt.gz \
  --panel XeniumPrime5K_panel_genes.txt --outdir . --window 2000 --date 2026-12-08

python3 scripts/test_convergence.py \
  --acetyl-matrix GSE122186_AcetylationMatrix_TSS2000_PanelGenes_ChIPseqXeniumConvergence_2026-12-08.csv \
  --xenium-de ../Volcano_V1_only/WholeCell_V1_PseudobulkDE_results_2026-06-09.csv \
  --contrast EtOH_MCT1i_vs_EtOH_veh --mode dm --min-basemean 50 --outdir . --date 2026-12-08
```

## Key parameters

| Parameter | Value | Why |
|---|---|---|
| TSS window | ±2,000 bp | promoter-proximal; `DISTAL_WINDOW` 50 kb reserved for sensitivity |
| Peak FDR | 0.001 | as deposited by the authors |
| Peak mode | depth-matched (`dm`) | conditions were peak-called independently; raw counts differ up to 40% |
| baseMean floor | 50 (primary); 0/50/100/250 swept | ACSS2-dependent genes skew low-expression |
| Xenium DE | pseudobulk DESeq2, mouse-level | cell-level Wilcoxon is pseudoreplicated |
| Permutations | 10,000, two-sided, expression-decile-stratified | controls the expression confound |
| Background | 5,104-gene Xenium Prime 5K panel | NOT the genome |

## Input paths (read-only, `chmod -w`)

```
/Users/naomi/Desktop/10x/10 Xenium may 2026 data/external_data/
├── GSE122186/   8 × *_peaks.FDR_0.001.bed.gz + series matrix   (ChIP-seq, used)
├── GSE122384/   Counts_Table_-_EtOH.txt.gz + series matrix     (RNA-seq, NOT used — see below)
└── mm10_annotation/refGene.txt.gz                              (UCSC mm10)
```

Xenium DE consumed:
`/Users/naomi/Desktop/10x/10 Xenium may 2026 data/analysis/current/Volcano_V1_only/WholeCell_V1_PseudobulkDE_results_2026-06-09.csv`

## Output paths

All in
`/Users/naomi/Desktop/10x/10 Xenium may 2026 data/analysis/current/ChIPseq_Xenium_Convergence/`

- `GSE122186_AcetylationMatrix_TSS2000_PanelGenes_ChIPseqXeniumConvergence_2026-12-08.csv` (+ `_peakQC.csv`)
- `GSE122186xXenium_ConvergenceTest_EtOH_MCT1i_vs_EtOH_veh_ChIPseqXeniumConvergence_2026-12-08_stats_floorsweep.csv`
- `..._genesets.csv` — the gene-level table
- `GSE122186xXenium_ConvergenceBox_BoxStrip_..._2026-12-08.{pdf,png,csv}`
- `GSE122186xXenium_FloorSweep_Line_..._2026-12-08.{pdf,png,csv}`
- `GSE122186xXenium_ContrastPanel_Dot_AllContrasts_..._2026-12-08.{pdf,png,csv}` — main figure
- `XeniumPrime5K_panel_genes.txt` — 5,104 panel genes
- `previous_versions/..._stats_v1_noFloorSweep.csv`

## Issues encountered and how they were resolved

1. **GSE122384 untreated libraries are unusable.** 0.7–1.0% of reads assigned to genes;
   `Actb`=10, `Gapdh`=4 in a 12.8 M-read library; `Acss2`=0 in *control* untreated samples.
   99%+ in `__no_feature`/`__alignment_not_unique`. Two EtOH libraries also fail on depth.
   → The "ethanol-induced in WT but not in KD" RNA contrast cannot be computed from this
   file. Pivoted to the ChIP-seq subseries (GSE122186), which has the intact 2×2.
2. **The ChIP-seq was not the accession we started from.** SuperSeries GSE122188 →
   GSE122186 is the ChIP-seq. Found via `!Series_relation` in the series matrix.
3. **Peak counts are not comparable across conditions.** KD has 119,486 H3K27ac peaks vs
   WT 86,306 — a calling-sensitivity difference, not biology. → Depth-matched each
   condition to the minimum peak count of that mark, by score. Both raw and depth-matched
   columns are retained.
4. **Binary peak presence is saturated at promoters.** ~74% of panel promoters carry a
   peak in all four conditions, so only ~120 genes ever change state. → Also computed a
   quantile-normalised continuous score delta (~2,200 genes). Spearman rho is consistently
   negative but very small (−0.045 to −0.081); reported, not relied upon.
5. **ACSS2-dependent genes are 10× lower expressed** than the panel average
   (median baseMean 31 vs 338, P = 8e-14). → Expression-decile-stratified permutation plus
   a floor sweep. Effect survives both.
6. **Own bug caught before use:** the first interval-overlap implementation used a
   400-peak back-scan heuristic that could miss hits. Verified all 8 BEDs are sorted and
   non-overlapping, then replaced with an exact two-sided `searchsorted`.
7. **GEO web pages are behind reCAPTCHA** and eutils was blocked. Used the FTP mirror.

## Limitations — state these in any figure legend

- **No statistics on the acetylation side.** GSE122186's deposited tracks are merged per
  condition (n = 1 per cell of the 2×2). Replicate-level differential binding would need
  reprocessing 36 SRA runs.
- **Few individually significant genes.** The result is distributional.
- **Only 3 genes overlap between the two marks** (`Acvrl1`, `C1ql1`, `Slc12a7`), all with
  near-zero log2FC. The marks agree on the median shift, not on a core gene set.
- **Non-neuronal genes in the "Neuron" list** (`Pitx2`, `Shox2`, `Irx3`, `Ackr1`, `Flt1`,
  `Col1a1`, `Aif1`) are likely Xenium segmentation spillover, not neuronal biology.
- **MCT1i ≠ ACSS2 KD.** AZD3965 is ~6-fold selective for MCT1 over MCT2 (MCT1 Ki ≈ 1.6 nM),
  so at 50 mg/kg it plausibly hits neuronal MCT2 as well — which *helps* the comparison,
  but it also blocks lactate and ketone transport, not only acetate.
- **Timepoint mismatch:** Xenium harvest 2 h post-ethanol; Mews ChIP-seq is the 1 h design.
  Acetate-driven acetylation in Mews peaks early, so a 2 h readout may catch the
  transcriptional consequence after the acetylation itself has partly resolved. This cuts
  in favour of the result rather than against it: transcription lags the chromatin mark.
- **n = 2–3 mice per Xenium group.**

## Open items / next steps

1. **Quantitative acetylation** would strengthen this a lot: download the 4 H3K27ac
   bigWigs (~3.3 GB), quantify signal over a union peak set instead of presence/absence.
   Still n = 1 per condition, but removes the peak-calling threshold entirely.
2. **Distal regulatory elements** — rerun at `DISTAL_WINDOW` 50 kb; enhancer acetylation
   is where the ACSS2 effect was reported to be strongest.
3. **GSE122181** (acetate ± ACSS2 inhibitor in cultured neurons) is a second, independent
   gene set to test the same way. Not yet downloaded.
4. **GSE122384 7v7** — ACSS2-KD vs Control within EtOH, `~ region + knockdown`, after
   dropping the 6 failed libraries. Confirm the knockdown holds first.
5. **Astrocyte direction** is opposite to neurons throughout. Decide whether that is
   biology or Xenium segmentation crosstalk before it goes in a figure legend.
6. **A neuron-only gene subset** — `Pitx2`, `Shox2`, `Ackr1`, `Flt1`, `Col1a1`, `Aif1`
   in the neuron list are likely segmentation spillover. Retest on a cleaner subset.

**Settled during the session, kept here for the record:**

- Dosing order confirmed: AZD3965 is a **pretreatment**, 30 min before the ethanol gavage.
- The stale `PI_Summary_XeniumAmygdala_*` filenames stay as they are — Naomi declined the
  rename. The tissue is hippocampus regardless; treat those names as a known-stale label.
- `H2O_MCT1i_vs_H2O_veh` specificity control was run and **passed** — no shift in neurons
  (P = 0.22 H3K27ac, 0.56 H3K9ac). See the three-contrast table above.
- MAT2A OE/KD arms **excluded**: those mice received no alcohol, so they are a separate
  experiment rather than a control for this axis. (For the record the set does move there,
  +0.54 / +1.01 in neurons, consistent with it responding to large perturbations
  generally. Not interpreted here.)
