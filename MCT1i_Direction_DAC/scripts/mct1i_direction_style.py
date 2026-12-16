"""Project-level style + threshold config for the MCT1i direction / DAC analysis.
Single source of truth: no other script in this analysis sets rcParams or colours."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT   = "MCT1iDirectionV1"
SOURCE    = "XeniumV1"
CELLTYPE  = "Neuron"

# thresholds (kept identical across every run of this analysis)
PADJ_CUTOFF   = 0.05
ETOH_BIN_LFC  = 0.25     # |log2FC| defining EtOH-up / EtOH-down bins
TOP_N_HEATMAP = 50       # mirrors build_heatmaps_crossCT.py selection
SEL_LFC, SEL_PADJ = 0.5, 1e-3

# colours
C_BG       = "#C9CDD2"   # all genes
C_SIG      = "#7B3294"   # MCT1i-significant
C_UP       = "#B2182B"   # EtOH-up bin
C_DOWN     = "#2166AC"   # EtOH-down bin
C_CTRL     = "#9E9E9E"   # MCT1i-alone control
C_NULL     = "#E08214"   # artifact / null reference line
C_ZERO     = "#444444"
C_TOPUP    = "#E31A1C"   # heatmap top-50 up
C_TOPDN    = "#1F78B4"   # heatmap top-50 down

FIGSIZE = (13.2, 4.4)
DPI     = 300

def apply():
    plt.rcParams.update({
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.family": "sans-serif", "font.size": 8,
        "axes.labelsize": 9, "axes.titlesize": 9.5, "axes.linewidth": 0.8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
    })

def stamp(analysis, plot, comparison, date, ext="pdf"):
    """Self-descriptive filename: source_analysis_plot_comparison_celltype_project_date."""
    parts = [SOURCE, analysis] + ([plot] if plot else []) + [comparison, CELLTYPE, PROJECT, date]
    return "_".join(parts) + "." + ext
