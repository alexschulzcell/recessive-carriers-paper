"""Shared style and helpers of all figures (AJHG format).

Format: width 178 mm (single column 86 mm), height at most 240 mm, every font at least 7 pt at final size, Arial, lines
0.25-1 pt, panel letters bold upper case at the top left, vector PDF (fonttype 42) and 600-dpi PNG.
Colours are fixed across figures: variant classes have a colour and a marker shape (never colour alone); cohorts are
shades of grey; organs are named in text and have no colour.

Inputs come from the results of the workflow (RC_RESULTS_DIR, see src/rcarriers/config.py); a few panels also read raw
inputs (RC_DATA_DIR). Outputs: figures/main/figN.{pdf,png}, figures/supplemental/figSN.{pdf,png} and the values shown in
each figure in figures/source_data/<figure>.tsv.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

from rcarriers import config  # noqa: E402

RES = config.RESULTS_DIR          # workflow results
DATA = config.DATA_DIR            # raw inputs
HERE = Path(__file__).resolve().parent
OUT_MAIN, OUT_SUPPLEMENTAL, SOURCE_DATA = HERE / "main", HERE / "supplemental", HERE / "source_data"
LAYOUT_CHECK = config.RESULTS_DIR / "figure_layout_check"   # crops of layout findings (not part of the repository)
for d in (OUT_MAIN, OUT_SUPPLEMENTAL, SOURCE_DATA):
    d.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
W1, W2, HEIGHT_MAX = 86 * MM, 178 * MM, 240 * MM
FONT_MIN, FONT_LETTER = 7.0, 9.0      # smallest font and panel letters (pt)
WIDTH_MM = (150, 177.0)               # allowed width of a figure (tight bounding box)

INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df", "#ffffff"
BLUE, ORANGE, AQUA, VIOLET, RED = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6", "#e34948"
NULLBAND = "#f0efec"

# variant classes: colour, marker, label
VARIANT_CLASS = {"plof": (BLUE, "o", "pLoF"), "mislc": (ORANGE, "s", "Missense"), "syn": (MUTED, "^", "Synonymous")}
# cohorts: shades of grey (blue and orange are reserved for pLoF and missense)
COHORT_COLOR = {"UKB": INK, "G&H": "#a9a8a2", "FG": "#6f6e69", "BBJ": "#6f6e69", "FMS": "#8a8984", "CHIP": "#c3c2bc"}
DIVERGING = LinearSegmentedColormap.from_list("div", ["#184f95", BLUE, "#9ec5f4", NULLBAND, "#f4a9a8", RED, "#9e2b2a"])

TRAIT_LABEL = {"hb": "Hemoglobin", "mcv": "MCV", "rbc": "RBC", "plt": "Platelets", "wbc": "WBC", "lymph": "Lymphocytes",
               "creat": "Creatinine", "cysc": "Cystatin C", "urate": "Urate", "urea": "Urea", "phosphate": "Phosphate",
               "alt": "ALT", "ast": "AST", "ggt": "GGT", "bili": "Bilirubin", "albumin": "Albumin", "ldl": "LDL", "hdl": "HDL",
               "tg": "Triglycerides", "chol": "Cholesterol", "glucose": "Glucose", "hba1c": "HbA1c", "fev1": "FEV1",
               "fvc": "FVC", "grip": "Grip strength", "fluidint": "Fluid intelligence", "reaction": "Reaction time",
               "height": "Height", "sitheight": "Sitting height", "ebmd": "Heel BMD", "sbp": "Systolic BP", "bmi": "BMI"}
ORGAN_LABEL = {"blood": "Blood", "immune": "Immune", "kidney": "Kidney", "liver": "Liver", "lipids": "Lipids",
               "glucose": "Glucose", "lung": "Lung", "muscle": "Muscle", "nervous": "Nervous", "skeletal": "Skeletal",
               "circulatory": "Circulatory"}


def _font_minimum():
    """Every font size passes through FontProperties.set_size; sizes below FONT_MIN are raised to FONT_MIN."""
    from matplotlib.font_manager import FontProperties
    if getattr(FontProperties.set_size, "_minimum", None) == FONT_MIN:
        return
    orig = getattr(FontProperties.set_size, "_orig", FontProperties.set_size)

    def set_size(self, size):
        orig(self, size)
        if self._size < FONT_MIN:
            self._size = FONT_MIN
    set_size._orig, set_size._minimum = orig, FONT_MIN
    FontProperties.set_size = set_size


def apply_style():
    _font_minimum()
    f = FONT_MIN
    plt.rcParams.update({
        "font.family": "Arial", "font.size": f, "axes.titlesize": f + 0.5, "axes.labelsize": f, "xtick.labelsize": f,
        "ytick.labelsize": f, "legend.fontsize": f, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
        "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "axes.edgecolor": INK2,
        "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF, "pdf.fonttype": 42, "ps.fonttype": 42,
        "svg.fonttype": "none", "legend.frameon": False, "legend.title_fontsize": f, "legend.handlelength": 1.0,
        "legend.handletextpad": 0.3, "lines.linewidth": 1.0, "hatch.linewidth": 0.5,
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular"})


def panel_letters(fig, rows):
    """Panel letters flush with the top left outer edge (including tick labels) of each axis.
    rows: list of rows, each a list of (ax, "a"); letters of one row are set at the same height."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for row in rows:
        bbs = [inv.transform_bbox(ax.get_tightbbox(r)) for ax, _ in row]
        top = max(b.y1 for b in bbs)
        for (ax, s), b in zip(row, bbs):
            fig.text(b.x0, top + 0.004, s.upper(), fontsize=FONT_LETTER, fontweight="bold", va="bottom", ha="left", color=INK)


def null_band(ax, axis="x", w=1.96):
    """Grey band |Z| < 1.96 (two-sided 5%) as a reading aid, line at 0."""
    (ax.axvspan if axis == "x" else ax.axhspan)(-w, w, color=NULLBAND, lw=0, zorder=0)
    (ax.axvline if axis == "x" else ax.axhline)(0, color=MUTED, lw=0.5, zorder=1)


def save(fig, name, check=True, ignore=()):
    """Check the layout (check_layout.py), then save PDF (vector) and PNG (600 dpi). Stops without saving if the check
    has findings, unless the script is called with --force."""
    target = OUT_SUPPLEMENTAL if name.startswith("figS") else OUT_MAIN
    if check:
        import warnings

        from check_layout import check as check_layout
        LAYOUT_CHECK.mkdir(parents=True, exist_ok=True)
        with warnings.catch_warnings(record=True) as warn:
            warnings.simplefilter("always")
            findings = check_layout(fig, name=name, ignore=ignore, crops=str(LAYOUT_CHECK / f"{name}_findings.png"))
        for w in warn:
            if "missing from font" in str(w.message):
                findings.append(f"glyph missing: {w.message}")
                print("  -", findings[-1])
        if findings and "--force" not in sys.argv:
            raise SystemExit(f"{name}: {len(findings)} layout findings, not saved")
    for ext in ("pdf", "png"):
        fig.savefig(target / f"{name}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight", pad_inches=0.02,
                    metadata={"CreationDate": None} if ext == "pdf" else None)
    print("written:", target / f"{name}.pdf")


def write_source_data(rows, name):
    """Values shown in a figure, one row per value, to figures/source_data/<name>.tsv."""
    import pandas as pd
    pd.DataFrame(rows).to_csv(SOURCE_DATA / f"{name}.tsv", sep="\t", index=False, float_format="%.4g", lineterminator="\n")


# ---------- building blocks of the schematic panels ----------
def schema_axes(ax):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    return ax


def box(ax, x, y, w, h, title, subtitle=None, fc=NULLBAND, ec="none", fs=None, fs2=None, ha="left", color=INK, bold=False):
    """Rounded box in axes coordinates (x, y = lower left corner) with a title and an optional grey subtitle."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.012", fc=fc, ec=ec, lw=0.6))
    fs = fs or FONT_MIN
    fs2 = fs2 or FONT_MIN
    tx = x + 0.035 * w if ha == "left" else x + w / 2
    kw = dict(va="center", ha=ha, fontweight="bold" if bold else "normal")
    if subtitle:
        ax.text(tx, y + h * 0.66, title, fontsize=fs, color=color, **kw)
        ax.text(tx, y + h * 0.29, subtitle, fontsize=fs2, color=INK2, va="center", ha=ha)
    else:
        ax.text(tx, y + h / 2, title, fontsize=fs, color=color, **kw)


def arrow(ax, xy0, xy1, color=MUTED, lw=0.6, head=4.5, style="-|>", **kw):
    ax.add_patch(FancyArrowPatch(xy0, xy1, arrowstyle=style, mutation_scale=head, color=color, lw=lw, shrinkA=0, shrinkB=0, **kw))


def alleles(ax, x, y, n_functional, b=0.028, h=0.062, gap=0.016, ok=BLUE, lost=RED):
    """Two alleles as rods: n_functional filled, the others outlined and struck through."""
    for j in range(2):
        x0 = x + j * (b + gap)
        good = j < n_functional
        ax.add_patch(FancyBboxPatch((x0, y - h / 2), b, h, boxstyle=f"round,pad=0,rounding_size={b * 0.45}",
                                    fc=ok if good else SURF, ec=ok if good else lost, lw=0.7))
        if not good:
            ax.plot([x0 + b * 0.15, x0 + b * 0.85], [y - h * 0.4, y + h * 0.4], color=lost, lw=0.7, solid_capstyle="round")


def axes_mm(fig, x, y, w, h, **kw):
    """Axes positioned in mm: x from the left, y = top edge from the top, width w, height h."""
    fw, fh = fig.get_figwidth() / MM, fig.get_figheight() / MM
    return fig.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh], **kw)


def p_text(p, prefix="P = "):
    """P value as in the text: < 0.001 as a x 10^b, otherwise rounded half up to 2-4 decimals."""
    from decimal import ROUND_HALF_UP, Decimal
    p = float(p)
    if p < 0.001:
        m, e = f"{p:.0e}".split("e")
        return f"{prefix}{int(m)}×10$^{{{int(e)}}}$"
    q = "0.0001" if p < 0.01 else "0.001" if p < 0.1 else "0.01"
    t = str(Decimal(repr(p)).quantize(Decimal(q), rounding=ROUND_HALF_UP))
    if p < 0.01:
        t = t.rstrip("0")
    return prefix + t


def signed(v, k=1):
    """Signed number with a true minus sign."""
    return f"{v:+.{k}f}".replace("-", "−")
