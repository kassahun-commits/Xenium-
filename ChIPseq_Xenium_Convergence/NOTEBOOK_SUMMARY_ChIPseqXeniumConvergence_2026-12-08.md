# Notebook summary — 2026-12-08 — ChIP-seq convergence with Xenium

Full session record. Enough to pick this up cold.

---

## 1. What was asked

Naomi has a Xenium Prime 5K spatial dataset (May 2026, **hippocampus**) with groups
including `H2O_veh`, `H2O_MCT1i`, `EtOH_veh`, `EtOH_MCT1i`, `ChronicEtOH`, plus unrelated
`MAT2A_OE` / `MAT2A_CM` arms.

Her question: **does blocking MCT1 (and therefore acetate uptake) block the
alcohol-responsive gene expression that depends on acetate-derived acetyl-CoA?** The
mechanistic premise is that less acetate reaching the cell means less ACSS2 substrate,
less histone acetylation, and so a blunted transcriptional response.

She proposed comparing against Mews et al. 2019 (alcohol → brain histone acetylation,
ACSS2-dependent), via two RNA-seq accessions from a prior summary: GSE122384 (in vivo
ethanol +/- ACSS2 KD) and GSE122181 (cultured neurons, acetate +/- ACSS2 inhibitor).

Clarified during the session:
- Tissue is **hippocampus**, not amygdala (several filenames say "Amygdala" and are wrong).
- Acute design: **2 g/kg ethanol by oral gavage**, **AZD3965 50 mg/kg**, 30 min apart,
  **harvest 2 h after ethanol**. *(Order still ambiguous — see open questions.)*
- Goal is two-part: (a) are MCT1i-dampened genes the same as the alcohol-responsive genes
  that lose acetylation under ACSS2 KD, and (b) are the alcohol-responsive genes themselves
  similar.
- **MAT2A OE/KD arms got no alcohol** and should be ignored for this question.

## 2. Decisions made, and why

**Switched the external dataset from the RNA-seq to the ChIP-seq.**
Her question is about acetylation. GSE122384 is "RNA-Seq II". The SuperSeries is
**GSE122188**, whose ChIP-seq subseries **GSE122186** has the complete 2×2
(Control/ACSS2-KD × Untreated/EtOH, H3K9ac + H3K27ac, 3 replicates, hippocampus).
Found through `!Series_relation` in the series matrix.

**Abandoned GSE122384 entirely after QC.** All four `Untreated` libraries assign only
0.7–1.0% of reads to genes (`Actb` = 10, `Gapdh` = 4 in a 12.8 M-read library; `Acss2` = 0
even in *Control* untreated). The "induced by ethanol in WT but not KD" contrast that the
dataset appears to offer **cannot be computed** from the deposited table. Two EtOH
libraries also fail on depth. The usable remainder is ACSS2-KD vs Control within EtOH,
7 vs 7 — kept as a possible secondary analysis, not run today.

**Inverted the logic of the comparison.** Her own `EtOH_veh_vs_H2O_veh` pseudobulk DE has
**0 significant genes** (Neuron) and 1 (Astrocyte) at n = 2 vs 2, so there was no
internally-defined alcohol-responsive set to filter on. Instead the gene set is defined
**entirely in the external ChIP-seq** and tested in her data. That removes circularity and
turned out to be what made the alcohol response visible at all.

**Used the pseudobulk DE, not the cell-level Wilcoxon.** `PI_Master_NvsA_V1_DE_*.csv`
reports thousands of hits for contrasts where the mouse-level DESeq2 reports none — cells
treated as replicates. Everything inferential here uses
`Volcano_V1_only/WholeCell_V1_PseudobulkDE_results_2026-06-09.csv`.

**Depth-matched the peak calls.** The four conditions were called independently and differ
by up to 40% in peak count (KD H3K27ac 119,486 vs WT 86,306). Raw presence/absence would
read calling sensitivity as biology. Each condition is truncated to the minimum peak count
of its mark, by score. Both raw and depth-matched columns are kept.

**Added an expression floor and an expression-matched null.** ACSS2-dependent genes are
10× lower expressed than panel average (median baseMean 31 vs 338, P = 8e-14), and low
counts give unstable log2FC. Permutations are stratified by baseMean decile, and the whole
analysis is swept over floors 0/50/100/250. The neuron effect *strengthens* with the
floor; the astrocyte effect collapses.

**Background is the 5,104-gene Xenium panel**, never the genome.

## 3. What was found

Neuron, H3K27ac, baseMean >= 50 — the ACSS2-dependent set:

| contrast | shift | expr-matched P |
|---|---|---|
| alcohol alone | **+0.457** | 0.0016 |
| alcohol + MCT1i | **−0.378** | 0.0012 |
| MCT1i without alcohol | +0.130 | 0.22 n.s. |

Up with alcohol, down when MCT1 is blocked, flat without alcohol. H3K9ac agrees on
direction; its alcohol-alone arm is not significant. Astrocytes mirror the pattern in the
opposite direction. Full numbers and caveats in
`ANALYSIS_SUMMARY_ChIPseqXeniumConvergence_2026-12-08.md`.

## 4. Problems hit, in order

1. GEO `acc.cgi` pages are behind reCAPTCHA; eutils also blocked. → FTP mirror
   (`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/<ACC>/suppl/`).
2. Initial env check used `python3 -I`, which suppresses user site-packages, so numpy/
   pandas/scipy looked missing. They are present under `/usr/bin/python3`.
   Scripts live in `scripts/` and take data paths as arguments, so the download
   directories are never on `sys.path`.
3. First interval-overlap implementation used a 400-peak back-scan heuristic that could
   miss hits. Verified all 8 BEDs are start-sorted and non-overlapping, then replaced with
   an exact two-sided `searchsorted`.
4. Permutation p of exactly `1/(N+1)` looked like a NaN bug. Checked: no NaNs, null SD
   0.053, observed −0.3075, z = −5.77. Genuine.
5. `s.shift` in the plotting script silently resolved to the DataFrame `.shift` method
   instead of the column. Renamed to `s["shift"]`.
6. Binary peak presence is saturated — ~74% of panel promoters carry a peak in all four
   conditions. Added a quantile-normalised continuous score delta; its Spearman rho is
   consistently negative but tiny (−0.045 to −0.081). Reported, not relied on.

## 5. Where everything is

Project: `/Users/naomi/Desktop/10x/10 Xenium may 2026 data/analysis/current/ChIPseq_Xenium_Convergence/`
Inputs (read-only): `/Users/naomi/Desktop/10x/10 Xenium may 2026 data/external_data/`
Repo: `git@github.com:kassahun-commits/Xenium-.git` — `.gitignore` tracks `*.py` only.

Folder layout follows the sibling `ACSS2_chromatin/` convention: outputs at the top,
superseded files in `previous_versions/`.

## 6. Open questions / next session

1. **AZD3965 timing** — "2 g/kg gavage given and 30 mins after the AZD3965 at 50 mg/kg"
   reads as inhibitor *after* ethanol, but pharmacologically a pretreatment is more usual.
   Needs confirming before the methods text is written. Harvest is 2 h post-ethanol
   (Mews ChIP-seq is a 1 h design — a real mismatch to state).
2. **Quantitative acetylation** — the deposited tracks are merged per condition (n = 1 per
   cell of the 2×2), so there is no statistic on the acetylation side. Downloading the 4
   H3K27ac bigWigs (~3.3 GB) and quantifying over a union peak set would remove the
   peak-calling threshold, though still without replicates. Real differential binding needs
   the 36 SRA runs reprocessed.
3. **Distal elements** — rerun at `DISTAL_WINDOW` = 50 kb. Enhancers are where the ACSS2
   effect was reported strongest; promoters are saturated.
4. **GSE122181** (acetate ± ACSS2 inhibitor, cultured neurons) — independent second gene
   set, same test. Not downloaded.
5. **GSE122384 7v7** — ACSS2-KD vs Control within EtOH, `~ region + knockdown`. Confirm the
   knockdown holds first (raw `Acss2` CPM 9–26 in KD vs 21–33 in control is only ~40% and
   noisy). If it does not, treat that arm as weak evidence.
6. **Astrocyte direction** — opposite to neurons throughout. Biology or segmentation
   crosstalk? Decide before it goes in a legend.
7. **Rename** `PI_Summary_XeniumAmygdala_*` (1 in `current/`, 2 in `previous_versions/`)
   to `XeniumHippocampus`, old names preserved in `previous_versions/`. Not done — waiting
   on the go-ahead.
8. **Non-neuronal genes** in the neuron ACSS2-dependent list (`Pitx2`, `Shox2`, `Irx3`,
   `Ackr1`, `Flt1`, `Col1a1`, `Aif1`) are probably segmentation spillover. A cleaner
   neuron-only subset would be worth testing.
