"""Figure 3. The direction of association replicates in cohorts without UK Biobank participants.

A  Cohorts (sample sizes from the source studies and the pre-specification documents).
B  Height enrichment of recessive dysplasia genes against nonskeletal recessive genes (Z), with the control comparison
   of nonskeletal recessive genes against all genes (10_skeletal_example/height_enrichment_min10.tsv;
   05_replication/genes_and_health_burden.tsv, independent_cohorts.tsv, {finngen,biobank_japan}_tests_1-3.tsv).
C  Organ-matched enrichment (03_organ_matched_test/enrichment_sources_of_bias.tsv and the replication tables above).
D  Direction test, the primary replication test (04_direction_test/direction_by_gene_tests.tsv;
   05_replication/genes_and_health_direction_tests.tsv, direction_variant_level.tsv, {cohort}_test_4.tsv); Fisher
   combinations across FinnGen, BioBank Japan and G&H (finngen_vs_biobank_japan.tsv) and across G&H, FMS and exome chip.
E  Agreement of gene values between cohorts, Spearman rho with 95% CI from Fisher's z (gene_level_consistency.tsv,
   {cohort}_tests_5-8.tsv, finngen_vs_biobank_japan.tsv).
F  Prediction recorded on October 20, 2026, tested in FinnGen and BioBank Japan ({cohort}_tests_5-8.tsv). "n.t.", not
   testable under the pre-specified minimum; such values are never shown.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from scipy.stats import combine_pvalues

from style import (BLUE, GRID, INK, INK2, MM, MUTED, NULLBAND, ORANGE, RES, SURF, VARIANT_CLASS, W2, apply_style, axes_mm,
                   p_text, panel_letters, save, signed, write_source_data)


def read(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


# ---------------- values from the workflow results ----------------
HEIGHT = read("10_skeletal_example/height_enrichment_min10.tsv")
HEIGHT = HEIGHT[(HEIGHT.pheno == "height") & (HEIGHT.stat == "z2")]
INDEP = read("05_replication/independent_cohorts.tsv")
GH_BURDEN = read("05_replication/genes_and_health_burden.tsv")
VARIANT_DIR = read("05_replication/direction_variant_level.tsv")
UKB_BIAS = read("03_organ_matched_test/enrichment_sources_of_bias.tsv").set_index("analysis")
CONSISTENCY = read("05_replication/gene_level_consistency.tsv").set_index("test")
UKB_DIR = read("04_direction_test/direction_by_gene_tests.tsv")
GH_DIR = read("05_replication/genes_and_health_direction_tests.tsv")
FG_BBJ = read("05_replication/finngen_vs_biobank_japan.tsv")
COHORT_FILE = {"FG": "finngen", "BBJ": "biobank_japan"}
T13 = {k: read(f"05_replication/{f}_tests_1-3.tsv") for k, f in COHORT_FILE.items()}
T4 = {k: read(f"05_replication/{f}_test_4.tsv") for k, f in COHORT_FILE.items()}
T58 = {k: read(f"05_replication/{f}_tests_5-8.tsv").set_index("test") for k, f in COHORT_FILE.items()}
source = []


def first(x, col="dz"):
    return float(x[col].iloc[0]) if len(x) else np.nan


def indep(test, cohort, s, comparison=None):
    x = INDEP[(INDEP.test == test) & (INDEP.cohort == cohort) & (INDEP.set == s) & ((INDEP.comparison == comparison) if comparison else True)]
    return first(x)


def gh_burden(test, s, comparison=None):
    x = GH_BURDEN[(GH_BURDEN.test == test) & (GH_BURDEN.set == s) & ((GH_BURDEN.comparison == comparison) if comparison else True)]
    return first(x)


def ukb_height(s, test="AR_nos", control="AR_nonskel"):
    return first(HEIGHT[(HEIGHT.bset == s) & (HEIGHT.test == test) & (HEIGHT.ctrl == control)])


def t13(k, test, s, comparison=None):
    x = T13[k][(T13[k].test == test) & (T13[k].set == s) & ((T13[k].comparison == comparison) if comparison else True)]
    return (first(x), first(x, "p"), int(x.n.iloc[0])) if len(x) else (np.nan, np.nan, 0)


def t4(k, s):
    x = T4[k][(T4[k].set == s) & (T4[k].analysis == "primary")].iloc[0]
    return x.dz, x.p


CONTROL = "control: AR_nonskel vs pool"
ROWS = ["UKB", "GHb", "FG", "BBJ", "GHv", "FMS", "CHIP"]          # gene burden first, then variant level
LABEL = {"UKB": "UKB", "GHb": "G&H", "FG": "FinnGen", "BBJ": "BBJ", "GHv": "G&H", "FMS": "FMS", "CHIP": "Exome chip"}
FISHER_ROWS = ["FG + BBJ + G&H", "G&H + FMS + chip"]

# B: height, dysplasia vs nonskeletal recessive genes; per row (pLoF, missense/coding, synonymous, pLoF control)
B = {"UKB": (ukb_height("plof"), ukb_height("mislc"), ukb_height("syn"), ukb_height("plof", "AR_nonskel", "pool")),
     "GHb": (gh_burden("T1", "plof", "AR_nonskel"), gh_burden("T1", "mis", "AR_nonskel"), gh_burden("T1", "syn", "AR_nonskel"),
             gh_burden("T1", "plof", CONTROL)),
     **{k: (indep("T1", c, "plof", "AR_nonskel"), indep("T1", c, "coding", "AR_nonskel"), np.nan, indep("T1", c, "plof", CONTROL))
        for k, c in [("GHv", "GH"), ("FMS", "FMS"), ("CHIP", "CHIP")]},
     "FG": (t13("FG", "T1", "plof", "AR_nonskel")[0], t13("FG", "T1", "coding", "AR_nonskel")[0], np.nan, t13("FG", "T1", "plof", CONTROL)[0]),
     "BBJ": (np.nan, t13("BBJ", "T1", "coding", "AR_nonskel")[0], np.nan, np.nan)}
assert np.isnan(t13("BBJ", "T1", "plof", "AR_nonskel")[0])          # pre-specified: fewer than 20 genes, not testable
P_FISHER_B = combine_pvalues([first(INDEP[(INDEP.test == "T1") & (INDEP.cohort == c) & (INDEP.set == "plof") & (INDEP.comparison == "AR_nonskel")], "p")
                              for c in ("GH", "FMS", "CHIP")], method="fisher")[1]

# C: organ-matched enrichment
C = {"UKB": tuple(float(str(UKB_BIAS.loc["V0 all traits", m]).split("(")[0]) for m in ("plof", "mislc", "syn")),
     "GHb": (gh_burden("T2", "plof"), gh_burden("T2", "mis"), gh_burden("T2", "syn")),
     **{k: (indep("T2", c, "plof"), indep("T2", c, "coding"), np.nan) for k, c in [("GHv", "GH"), ("FMS", "FMS"), ("CHIP", "CHIP")]},
     **{k: (t13(k, "T2", "plof")[0], t13(k, "T2", "coding")[0], np.nan) for k in ("FG", "BBJ")}}
C_P = {k: (t13(k, "T2", "plof")[1], t13(k, "T2", "coding")[1]) for k in ("FG", "BBJ")}


# D: direction test, primary analysis
def test_row(T, name):
    x = T[T.analysis == name].iloc[0]
    return x.dz, x.p


def variant_dir(cohort, s):
    return first(VARIANT_DIR[(VARIANT_DIR.cohort == cohort) & (VARIANT_DIR.set == s) & (VARIANT_DIR.analysis == "primary")])


UKB_D = {k: test_row(UKB_DIR, k) for k in ("T10-7 pLoF", "missense", "synonymous (control)")}
GH_D = {k: test_row(GH_DIR, k) for k in ("mask A (pLoF)", "mask C (pLoF+missense)", "mask D (synonymous, control)")}
D = {"UKB": (UKB_D["T10-7 pLoF"][0], UKB_D["missense"][0], UKB_D["synonymous (control)"][0]),
     "GHb": (GH_D["mask A (pLoF)"][0], GH_D["mask C (pLoF+missense)"][0], GH_D["mask D (synonymous, control)"][0]),
     **{k: (variant_dir(c, "plof"), variant_dir(c, "coding"), np.nan) for k, c in [("GHv", "GH"), ("FMS", "FMS"), ("CHIP", "CHIP")]},
     **{k: (t4(k, "plof")[0], t4(k, "coding")[0], np.nan) for k in ("FG", "BBJ")}}
D_P = {"UKB": (UKB_D["T10-7 pLoF"][1], None), "GHb": (GH_D["mask A (pLoF)"][1], GH_D["mask C (pLoF+missense)"][1]),
       **{k: (t4(k, "plof")[1], t4(k, "coding")[1]) for k in ("FG", "BBJ")}}
FISHER_FG_BBJ_GH = {s: first(FG_BBJ[(FG_BBJ.test == "X2") & (FG_BBJ.set == s)], "p") for s in ("plof", "coding")}
FISHER_GH_FMS_CHIP = {s: first(VARIANT_DIR[(VARIANT_DIR.analysis == "Fisher combination") & (VARIANT_DIR.set == s)], "p")
                      for s in ("plof", "coding")}

# E: agreement of gene values between cohorts (Spearman rho, n, p)
X1 = {s: FG_BBJ[(FG_BBJ.test == "X1") & (FG_BBJ.set == s)].iloc[0] for s in ("plof", "coding")}
PAIRS = [("UKB–G&H", CONSISTENCY.loc["P2 UKB-G&H", ["stat", "n", "p"]].values, "plof"),
         ("UKB–FinnGen", T58["FG"].loc["P2 UKB-FG", ["stat", "n", "p"]].values, "plof"),
         ("UKB–BBJ", T58["BBJ"].loc["P2 UKB-BBJ", ["stat", "n", "p"]].values, "plof"),
         ("FinnGen–G&H", T58["FG"].loc["P2 FG-G&H", ["stat", "n", "p"]].values, "plof"),
         ("BBJ–G&H", T58["BBJ"].loc["P2 BBJ-G&H", ["stat", "n", "p"]].values, "plof"),
         ("FinnGen–BBJ", (X1["plof"].value, X1["plof"].n, X1["plof"].p), "plof"),
         ("FinnGen–BBJ", (X1["coding"].value, X1["coding"].n, X1["coding"].p), "coding")]

# F: recorded prediction (P1): pairs, genes, mean, permutation mean and SD, Z, P
P1 = {(k, m): tuple(T58[k].loc[f"P1 {m}", ["n", "n_genes", "stat", "perm_mean", "perm_sd", "dz", "p"]].astype(float))
      for k in ("FG", "BBJ") for m in ("plof", "plofmis")}
MIN_PAIRS = 100   # pre-specified: fewer than 100 pairs -> not testable
assert P1[("BBJ", "plof")][0] < MIN_PAIRS

for k, values in (("B", B), ("C", C), ("D", D)):
    for row, v in values.items():
        for j, m in enumerate(("plof", "missense_or_coding", "synonymous", "plof_control")[:len(v)]):
            source.append(dict(panel=k, row=LABEL[row] + (" (gene burden)" if row in ("UKB", "GHb") else " (variant level)"),
                               variant_class=m, value=v[j], quantity="Z"))
for lab, (r, n, p), m in PAIRS:
    source.append(dict(panel="E", row=lab, variant_class=m, value=r, n=n, p=p, quantity="Spearman rho"))
for (k, m), v in P1.items():
    source.append(dict(panel="F", row=k, variant_class=m, value=v[2], n=v[0], n_genes=v[1], perm_mean=v[3], perm_sd=v[4], z=v[5], p=v[6],
                       quantity="mean z in the predicted direction"))

# ---------------- figure (layout in mm) ----------------
apply_style()
fig = plt.figure(figsize=(W2, 224 * MM))
NT = "n.t."

# ---------- A cohorts ----------
axa = axes_mm(fig, 0.5, 6, 176.5, 60)
axa.set_axis_off()
axa.set_xlim(0, 176.5)
axa.set_ylim(60, 0)
header = ["Cohort", "Ancestry", "Data", "n", "Traits", "Role"]
xs = [1.5, 34, 63, 109, 147, 163]
# Sample sizes of the cohorts as reported by the source studies. FinMetSeq: 19,292 sequenced participants (Locke et al.
# 2019, Nature 572:323); per trait up to 19,289 (column NS of the summary statistics). Exome chip: from 111,666 (CKDGen
# eGFR, Li et al. 2017, column N) to 458,927 (GIANT height discovery stage, Marouli et al. 2017, Nature 542:186; the
# file has no N column). GLGC lipids up to 316,391 (column N).
cohorts = [("UK Biobank (UKB)", "Mainly European", "Exome; gene burden\n(Genebass)", "394,841", "31", "Discovery"),
           ("Genes & Health (G&H)", "British South Asian", "Exome; gene burden\nand variant level", "≈33,000 analyzed", "24 / 12", "Replication"),
           ("FinnGen", "Finnish", "Imputed GWAS;\nvariant level", "Height 364,515;\nlabs up to 447,271", "23", "Replication"),
           ("BioBank Japan (BBJ)", "Japanese", "Imputed GWAS;\nvariant level", "Height 165,056;\nlabs 46,848–154,355", "23", "Replication"),
           ("FinMetSeq (FMS)", "Finnish", "Exome; variant level", "19,292", "6", "Replication"),
           ("Exome chip (pre-UKB)", "Mainly European", "Array; variant level", "112,000–459,000", "Height, lipids,\nblood, kidney", "Replication")]
for x, t in zip(xs, header):
    axa.text(x, 2.0, t, fontweight="bold", va="center")
RH = 7.6
for i, r in enumerate(cohorts):
    y = 9.6 + i * (RH + 0.6)
    axa.add_patch(FancyBboxPatch((0.0, y - RH / 2), 176.5, RH, boxstyle="round,pad=0,rounding_size=0.8", fc=NULLBAND, ec="none"))
    for j, (x, t) in enumerate(zip(xs, r)):
        axa.text(x, y, t, va="center", color=INK if j in (0, 5) else INK2, fontweight="bold" if (j == 0 and i == 0) else "normal",
                 linespacing=1.0)
axa.text(xs[0], 9.6 + 6 * (RH + 0.6) - 1.6, "No cohort overlaps with UKB. FinnGen shares FINRISK participants with FMS and "
         "exome-chip studies and is not combined with them.", va="center", color=INK2)

# ---------- B, C, D forest plots ----------
Y_FISHER = [len(ROWS) + 0.55, len(ROWS) + 1.55]   # text rows of the Fisher combinations
YLIM = (Y_FISHER[-1] + 0.55, -0.65)
TOP, H_FOREST = 80, 72
X_LEFT = 31   # left edge of B (row labels and data-level brackets to the left of it)
axb = axes_mm(fig, X_LEFT, TOP, 34, H_FOREST)
axc = axes_mm(fig, X_LEFT + 38, TOP, 46, H_FOREST)
axd = axes_mm(fig, X_LEFT + 88, TOP, 56, H_FOREST)
OFF3, OFF2 = (-0.3, 0.1, 0.4), (-0.2, 0.2)   # marker offsets within a row: with / without synonymous


def ypos(i, j, k, values):
    """y of a marker (j 0 pLoF, 1 missense/coding); without a synonymous value both markers move to the row centre."""
    return i + (OFF2[j] if np.isnan(values[k][2]) else OFF3[j])


def forest(ax, values, xlabel, xlim, control=False):
    y1 = len(ROWS) - 0.5
    ax.fill_betweenx([-0.65, y1], -1.96, 1.96, color=NULLBAND, lw=0, zorder=0)
    ax.plot([0, 0], [-0.65, y1], color=MUTED, lw=0.5, zorder=1)
    ax.axhline(y1, color=INK2, lw=0.5, zorder=1)          # below: Fisher combinations (text only)
    ax.axhline(1.5, color=GRID, lw=0.6, zorder=0)         # gene burden | variant level
    for i, k in enumerate(ROWS):
        v = values[k]
        for j, m in enumerate(("plof", "mislc", "syn")):
            if j < len(v) and np.isfinite(v[j]):
                c, mk, _ = VARIANT_CLASS[m]
                ax.scatter(v[j], ypos(i, j, k, values), s=12, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
        if control and len(v) > 3 and np.isfinite(v[3]):
            ax.scatter(v[3], ypos(i, 0, k, values), s=11, marker="o", facecolor=SURF, edgecolor=BLUE, lw=0.6, zorder=3)
    ax.set_ylim(*YLIM)
    ax.set_xlim(*xlim)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(xlim[0], xlim[1])
    ax.set_xlabel(xlabel)


def value_label(ax, x, y, txt, c, bold=False, dx=0.45):
    ax.text(x + dx, y, txt, color=c, va="center", ha="left", fontweight="bold" if bold else "normal",
            bbox=dict(boxstyle="square,pad=0.05", fc=SURF, ec="none", alpha=0.9), zorder=5)


forest(axb, B, "Height enrichment: dysplasia vs\nnonskeletal recessive genes (Z)", (-3, 13.5), control=True)
forest(axc, C, "Organ-matched enrichment\n(permutation Z)", (-3, 17.5))
forest(axd, D, "Direction test, primary\n(permutation Z)", (-3, 13))
axb.set_xticks([0, 5, 10])
axc.set_xticks([0, 5, 10, 15])
axd.set_xticks([0, 5, 10])
X_BRACKET = -24.5 / 34    # data-level brackets 24.5 mm left of B
for i, k in enumerate(ROWS):
    axb.text(-0.05, i, LABEL[k], transform=axb.get_yaxis_transform(), ha="right", va="center")
for i, t in enumerate(FISHER_ROWS):
    axb.text(-0.05, Y_FISHER[i], t, transform=axb.get_yaxis_transform(), ha="right", va="center", color=INK2)
for (y0, y1, t) in [(-0.4, 1.4, "Gene\nburden"), (1.6, len(ROWS) - 0.6, "Variant level"), (Y_FISHER[0] - 0.35, Y_FISHER[1] + 0.35, "Fisher")]:
    axb.plot([X_BRACKET, X_BRACKET], [y0, y1], transform=axb.get_yaxis_transform(), color=INK2, lw=0.6, clip_on=False)
    axb.text(X_BRACKET - 0.03, (y0 + y1) / 2, t, transform=axb.get_yaxis_transform(), rotation=90, ha="right", va="center", linespacing=1.0)
# values next to the markers: UKB (pLoF), FinnGen and BBJ (pLoF and coding)
value_label(axb, B["UKB"][0], ypos(0, 0, "UKB", B), f"{B['UKB'][0]:.1f}", BLUE)
for k in ("FG", "BBJ"):
    i = ROWS.index(k)
    for j, c in ((0, BLUE), (1, ORANGE)):
        if np.isfinite(B[k][j]):
            value_label(axb, B[k][j], ypos(i, j, k, B), signed(B[k][j]), c)
axb.text(-2.8, ypos(ROWS.index("BBJ"), 0, "BBJ", B), NT, color=BLUE, ha="left", va="center", style="italic",
         bbox=dict(boxstyle="square,pad=0.05", fc=SURF, ec="none"), zorder=5)
axb.text(-2.8, Y_FISHER[1], "pLoF " + p_text(P_FISHER_B), color=BLUE, ha="left", va="center")
value_label(axc, C["UKB"][0], ypos(0, 0, "UKB", C), f"{C['UKB'][0]:.1f}", BLUE)
for k in ("FG", "BBJ"):
    i = ROWS.index(k)
    for j, c in ((0, BLUE), (1, ORANGE)):
        value_label(axc, C[k][j], ypos(i, j, k, C), f"{signed(C[k][j])}, {p_text(C_P[k][j])}", c)
value_label(axd, D["UKB"][0], ypos(0, 0, "UKB", D), f"{D['UKB'][0]:.1f}", BLUE)
for k in ("GHb", "FG", "BBJ"):
    i = ROWS.index(k)
    for j, c in ((0, BLUE), (1, ORANGE)):     # pLoF of FinnGen and BBJ (pre-specified primary test) in bold
        value_label(axd, D[k][j], ypos(i, j, k, D), f"{signed(D[k][j])}, {p_text(D_P[k][j])}", c, bold=(j == 0 and k in ("FG", "BBJ")))
for yy, (pp, pc) in zip(Y_FISHER, [(FISHER_FG_BBJ_GH["plof"], FISHER_FG_BBJ_GH["coding"]),
                                    (FISHER_GH_FMS_CHIP["plof"], FISHER_GH_FMS_CHIP["coding"])]):
    axd.text(-2.8, yy, "pLoF " + p_text(pp), color=BLUE, ha="left", va="center")
    axd.text(5.4, yy, "coding " + p_text(pc), color=ORANGE, ha="left", va="center")
handles = [Line2D([], [], ls="", marker=VARIANT_CLASS[m][1], color=VARIANT_CLASS[m][0], mec=SURF, mew=0.3, ms=3.8, label=lab)
           for m, lab in (("plof", "pLoF"), ("mislc", "Missense (UKB) / coding"), ("syn", "Synonymous"))]
handles.append(Line2D([], [], ls="", marker="o", mfc=SURF, mec=BLUE, mew=0.6, ms=3.5, label="pLoF control, non-skeletal vs all genes (B)"))
axc.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.42, 1.0), ncol=4, borderaxespad=0.4, columnspacing=1.0, handletextpad=0.2)

# ---------- E agreement of gene values ----------
TOP2 = 177
axe = axes_mm(fig, 26, TOP2, 33, 40)
for i, (lab, (r, n, p), m) in enumerate(PAIRS):
    c, mk, _ = VARIANT_CLASS["plof" if m == "plof" else "mislc"]
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    axe.plot(np.tanh([z - 1.96 * se, z + 1.96 * se]), [i, i], color=c, lw=0.8, solid_capstyle="butt", zorder=2)
    axe.scatter(r, i, s=13, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
    axe.text(1.06, i, f"{signed(r, 3)}, {p_text(p)}", transform=axe.get_yaxis_transform(), va="center", ha="left", color=INK2)
axe.axvline(0, color=MUTED, lw=0.5, zorder=1)
axe.set_yticks(range(len(PAIRS)), [f"{lab} ({int(n):,})" for lab, (r, n, p), m in PAIRS])
axe.tick_params(axis="y", length=0)
axe.set_ylim(len(PAIRS) - 0.5, -0.6)
axe.set_xlim(-1, 1)
axe.set_xticks([-1, -0.5, 0, 0.5, 1], ["−1", "−0.5", "0", "0.5", "1"])
axe.set_xlabel("Spearman ρ of gene values\n(95% CI); genes in parentheses")
axe.text(1.06, -0.75, "ρ, P", transform=axe.get_yaxis_transform(), va="bottom", ha="left", color=INK2)

# ---------- F recorded prediction ----------
axf = axes_mm(fig, 124, TOP2, 46, 40)
rows_f = [("FG", "plof", "FinnGen, pLoF"), ("FG", "plofmis", "FinnGen, coding"), ("BBJ", "plof", "BBJ, pLoF"), ("BBJ", "plofmis", "BBJ, coding")]
labels = []
for i, (k, m, lab) in enumerate(rows_f):
    n_pairs, n_genes, obs, pm, psd, z, pp = P1[(k, m)]
    c, mk, _ = VARIANT_CLASS["plof" if m == "plof" else "mislc"]
    labels.append(f"{lab} ({int(n_pairs):,} pairs)")
    if n_pairs < MIN_PAIRS:
        axf.text(0.004, i, f"{NT} (< {MIN_PAIRS} pairs)", color=c, va="center", ha="left", style="italic")
        continue
    axf.plot([pm - 1.96 * psd, pm + 1.96 * psd], [i, i], color=GRID, lw=3.4, solid_capstyle="butt", zorder=1)
    axf.plot([pm, pm], [i - 0.2, i + 0.2], color=MUTED, lw=0.6, zorder=2)
    axf.scatter(obs, i, s=14, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
    axf.text(max(obs, pm + 1.96 * psd) + 0.008, i, f"Z {signed(z)}, {p_text(pp)}", color=c, va="center", ha="left")
axf.axvline(0, color=MUTED, lw=0.5, zorder=0)
axf.set_yticks(range(len(rows_f)), labels)
axf.tick_params(axis="y", length=0)
axf.set_ylim(len(rows_f) - 0.5, -0.6)
axf.set_xlim(-0.02, 0.215)
axf.set_xticks([0, 0.1, 0.2], ["0", "0.1", "0.2"])
axf.set_xlabel("Prediction recorded before download:\nmean z in the predicted direction")
axf.legend(handles=[Line2D([], [], color=GRID, lw=3.4, label="Permutation null (95%; tick, mean)")], loc="lower right",
           bbox_to_anchor=(1.0, 1.0), borderaxespad=0.3, handlelength=1.6, handletextpad=0.5)

panel_letters(fig, [[(axa, "a")], [(axb, "b"), (axc, "c"), (axd, "d")], [(axe, "e"), (axf, "f")]])
write_source_data(source, "fig3")
save(fig, "fig3")
