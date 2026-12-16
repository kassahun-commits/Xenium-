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
# House rule for the cell-level Wilcoxon table, matching build_heatmaps_crossCT.py.
# The Wilcoxon treats cells as replicates (n = 2 vs 2 mice), so a p-value alone calls
# ~29% of the panel significant at 4% fold changes; the effect-size floor is required.
WILCOX_PADJ   = 1e-3
WILCOX_LFC    = 0.5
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

def _num(x):
    """1.0 -> 1p0, -0.5 -> neg0p5 (same convention as build_heatmaps_crossCT.py)."""
    return str(x).replace("-", "neg").replace(".", "p")


def band_tag(white_lo, white_hi, clip):
    """e.g. whiteneg1p0to1p0clip3 — matches the existing V1/V2 heat map naming."""
    return f"white{_num(white_lo)}to{_num(white_hi)}clip{_num(clip)}"


def stamp(analysis, plot, comparison, date, extra=None, ext="pdf"):
    """Self-descriptive filename:
    source_analysis_plot_comparison_celltype[_extra]_project_date."""
    parts = [SOURCE, analysis] + ([plot] if plot else []) + [comparison, CELLTYPE]
    if extra:
        parts.append(extra)
    parts += [PROJECT, date]
    return "_".join(parts) + "." + ext


# --- diverging colormap with a flat white band ------------------------------
# Same construction as build_heatmaps_crossCT.py, so this project matches the
# existing V1/V2 heat maps (the "whiteneg1p0to1p0" style).
HEAT_CLIP     = 3.0     # colour saturates at +/- this
HEAT_WHITE_LO = -0.5    # values in [WHITE_LO, WHITE_HI] render flat white
HEAT_WHITE_HI = 0.5

def heat_cmap(clip=HEAT_CLIP, white_lo=HEAT_WHITE_LO, white_hi=HEAT_WHITE_HI,
              base="RdBu_r", n=256):
    """Diverging map whose [white_lo, white_hi] band is flat white; the base
    map's white->dark gradient is compressed into |v| > white_hi."""
    from matplotlib.colors import LinearSegmentedColormap
    base_c = plt.get_cmap(base)
    if white_lo is None or white_hi is None:
        cmap = base_c.copy()
    else:
        vmin, vmax = -clip, clip
        cols = []
        for i in range(n):
            v = vmin + (i / (n - 1)) * (vmax - vmin)
            if v <= white_lo:
                pp = 0.5 * (v - vmin) / (white_lo - vmin) if white_lo > vmin else 0.0
            elif v >= white_hi:
                pp = 0.5 + 0.5 * (v - white_hi) / (vmax - white_hi) if vmax > white_hi else 1.0
            else:
                pp = 0.5
            cols.append(base_c(pp))
        cmap = LinearSegmentedColormap.from_list("rdbu_whiteband", cols, N=n)
    cmap = cmap.copy()
    cmap.set_bad("#E8E8E8")
    return cmap
