"""Project-level style/config for ChIPseq_Xenium_Convergence.

Single source of truth for visual parameters and analytical thresholds.
Import this; do not redefine colours, fonts or cutoffs in individual scripts.
"""
import matplotlib

PROJECT = "ChIPseqXeniumConvergence"

# ---- analytical parameters (fixed across every run in this project) ----
TSS_WINDOW        = 2000      # bp either side of TSS for promoter-proximal calls
DISTAL_WINDOW     = 50000     # bp, reported separately as a sensitivity analysis
PEAK_FDR          = 0.001     # as called by the authors in the deposited BEDs
PADJ_CUTOFF       = 0.05
LFC_CUTOFF        = 0.5
MAIN_CHROMS       = ["chr%d" % i for i in range(1, 20)] + ["chrX", "chrY"]

# ---- figure style ----
FIG_DPI      = 300
FONT_FAMILY  = "DejaVu Sans"
FONT_SIZE    = 8
LINEWIDTH    = 0.8
FIGSIZE_1COL = (3.4, 3.0)
FIGSIZE_2COL = (7.0, 3.6)

# ---- palette ----
C_ACSS2_DEP   = "#B2182B"   # EtOH-gained, ACSS2-dependent
C_ACSS2_INDEP = "#4393C3"   # EtOH-gained, ACSS2-independent
C_NOTGAINED   = "#9E9E9E"   # not EtOH-gained
C_NEURON      = "#2C5F8A"
C_ASTROCYTE   = "#C77B30"
C_ZERO        = "#444444"

MARK_ORDER = ["H3K27ac", "H3K9ac"]
COND_ORDER = ["WT.Untreated", "WT.EtOH", "KD.Untreated", "KD.EtOH"]


def apply():
    """Apply rcParams. Keeps all figure text as editable text (MEWS rule 4)."""
    matplotlib.rcParams.update({
        "pdf.fonttype": 42,        # TrueType -> text stays editable in Illustrator
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.family": "sans-serif",
        "font.sans-serif": [FONT_FAMILY],
        "font.size": FONT_SIZE,
        "axes.labelsize": FONT_SIZE,
        "axes.titlesize": FONT_SIZE + 1,
        "xtick.labelsize": FONT_SIZE - 1,
        "ytick.labelsize": FONT_SIZE - 1,
        "legend.fontsize": FONT_SIZE - 1,
        "axes.linewidth": LINEWIDTH,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 120,
        "savefig.dpi": FIG_DPI,
        "savefig.bbox": "tight",
    })


def stamp(source, analysis, comparison, date, plot=None, ext="pdf"):
    """Self-descriptive filename per MEWS rule 3."""
    parts = [source, analysis] + ([plot] if plot else []) + [comparison, PROJECT, date]
    return "_".join(p for p in parts if p) + "." + ext
