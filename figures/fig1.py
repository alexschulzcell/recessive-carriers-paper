"""Figure 1. Carriers show stronger associations with traits of the organs affected by the recessive disease.

A  Study design.
B  Gene x trait matrix: mean doubly centered z² of the genes of each organ, pLoF and synonymous variants
   (03_organ_matched_test/organ_trait_matrix_{plof,syn}.tsv).
C  Test 1 and the analyses of possible sources of bias, as permutation Z (Z_perm, column dz) with the null model named
   in each row (03_organ_matched_test/enrichment_models.tsv, enrichment_sources_of_bias.tsv, additional_traits.tsv).
D  Test 1 for each organ, all traits (03_organ_matched_test/enrichment_per_organ.tsv).
Source data: figures/source_data/fig1.tsv.
"""
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle

from style import (DIVERGING, INK, INK2, MM, RES, SURF, TRAIT_LABEL, VARIANT_CLASS, W2, alleles, apply_style, arrow,
                   axes_mm, box, null_band, panel_letters, save, schema_axes, write_source_data)

apply_style()
fig = plt.figure(figsize=(W2, 212 * MM))
ORG = {"blood": "Blood", "immune": "Immune", "kidney": "Kidney", "liver": "Liver", "lipids": "Lipids", "glucose": "Glucose",
       "lung": "Lung", "muscle": "Muscle", "nervous": "Nervous", "skeletal": "Skeletal", "circulatory": "Circulatory"}
ORGAN_TRAITS = {"blood": ["hb", "mcv", "rbc", "plt"], "immune": ["wbc", "lymph"],
                "kidney": ["creat", "cysc", "urate", "urea", "phosphate"], "liver": ["alt", "ast", "ggt", "bili", "albumin"],
                "lipids": ["ldl", "hdl", "tg", "chol"], "glucose": ["glucose", "hba1c"], "lung": ["fev1", "fvc"],
                "muscle": ["grip"], "nervous": ["fluidint", "reaction"], "skeletal": ["height", "sitheight", "ebmd"],
                "circulatory": ["sbp"]}
source = []

# ---------- A study design ----------
axa = schema_axes(axes_mm(fig, 0.5, 7, 54, 104))
BH, GAP, HEAD = 0.088, 0.034, 0.042


def header(y, t):
    axa.text(0.0, y, t, fontsize=7, fontweight="bold", va="top")
    return y - HEAD


def stack(y_top, n):
    return [y_top - BH - k * (BH + GAP) for k in range(n)]


y = header(0.995, "Functional gene copies")
dosage = [(2, "Noncarrier", "2 copies"), (1, "Heterozygous carrier", "1 copy; trait difference?"),
          (0, "Patient", "0 copies; recessive disease")]
for y0, (n_ok, label, sub) in zip(stack(y, 3), dosage):
    box(axa, 0.0, y0, 1.0, BH, "")
    alleles(axa, 0.035, y0 + BH / 2, n_ok, b=0.03, h=0.056, gap=0.022)
    axa.text(0.17, y0 + BH * 0.68, label, fontsize=7, va="center")
    axa.text(0.17, y0 + BH * 0.30, sub, fontsize=7, color=INK2, va="center")
y = header(y0 - 0.06, "Test 1")
steps = [("2,470 recessive genes", "OMIM diseases, HPO terms"),
         ("1,972 assigned to organs", "≥ 20% of HPO terms; 11 organs"),
         ("31 traits, 1 organ each", "UKB exomes, n = 394,841"),
         ("Organ-matched vs other", "z², gene and trait effects")]
ys = stack(y, len(steps))
for k, (y0, (t, s_)) in enumerate(zip(ys, steps)):
    box(axa, 0.0, y0, 1.0, BH, t, s_, ha="left")
    if k < len(steps) - 1:
        arrow(axa, (0.5, y0 - 0.006), (0.5, y0 - GAP + 0.006))


# ---------- B heat maps ----------
def matrix(mask):
    M = pd.read_csv(RES / f"03_organ_matched_test/organ_trait_matrix_{mask}.tsv", sep="\t", index_col=0)
    cols = [t for v in ORGAN_TRAITS.values() for t in v if t in M.columns]
    M = M[cols]
    M = M[[int(i.split("(")[1].rstrip(")")) >= 10 for i in M.index]]   # organs with at least 10 genes
    return M, cols


norm = TwoSlopeNorm(0, -1.5, 1.5)
axb = []
for r, (mask, label) in enumerate([("plof", "pLoF"), ("syn", "Synonymous")]):
    M, cols = matrix(mask)
    for org_label, row in M.iterrows():
        for t, v in row.items():
            source.append(dict(panel="B", mask=mask, organ=org_label.split(" (")[0], genes=int(org_label.split("(")[1].rstrip(")")),
                               trait=t, value=v, quantity="mean of centered z2 of the organ's genes"))
    ax = axes_mm(fig, 84, 24 + r * 46, 71, 42)
    axb.append(ax)
    im = ax.imshow(M.values.clip(-1.5, 1.5), cmap=DIVERGING, norm=norm, aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(len(cols) + 1) - .5, minor=True)
    ax.set_yticks(np.arange(len(M) + 1) - .5, minor=True)
    ax.grid(which="minor", color=SURF, lw=0.35)
    ax.tick_params(which="both", length=0)
    for i, row in enumerate(M.index):
        js = [cols.index(t) for t in ORGAN_TRAITS.get(row.split(" (")[0], []) if t in cols]
        if js:   # outline of the organ-matched pairs
            ax.add_patch(Rectangle((min(js) - .5, i - .5), len(js), 1, fill=False, ec=INK, lw=0.8, zorder=5))
    ax.set_yticks(range(len(M.index)), [f'{ORG[i.split(" (")[0]]} ({int(i.split("(")[1].rstrip(")")):,})' for i in M.index])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.annotate(label, xy=(-0.36, 0.5), xycoords="axes fraction", rotation=90, ha="center", va="center", fontsize=7)
    ax.plot([-0.335, -0.335], [0.02, 0.98], transform=ax.transAxes, color=INK2, lw=0.6, clip_on=False)
    if r == 0:
        ax.set_xticks([])
    else:
        ax.set_xticks(range(len(cols)), [TRAIT_LABEL[c] for c in cols], rotation=90, ha="center")
cax = axes_mm(fig, 160, 30, 2.4, 22)
cb = fig.colorbar(im, cax=cax)
cb.outline.set_visible(False)
cb.ax.tick_params(length=1.5, width=0.4)
cb.ax.set_title("Mean\ncentered z²", fontsize=7, loc="left", pad=3)
_pos = cax.get_position()
_hq = _pos.width * fig.get_figwidth() / (_pos.height * fig.get_figheight())
_yq = -0.16 - _hq
cax.add_patch(Rectangle((0, _yq), 1, _hq, transform=cax.transAxes, fill=False, ec=INK, lw=0.8, clip_on=False))
cax.text(1.8, _yq + _hq / 2, "Organ-\nmatched", transform=cax.transAxes, fontsize=7, va="center", ha="left", linespacing=1.0)

# ---------- C test 1 and sources of bias ----------
T_MODELS = pd.read_csv(RES / "03_organ_matched_test/enrichment_models.tsv", sep="\t")
T_BIAS = pd.read_csv(RES / "03_organ_matched_test/enrichment_sources_of_bias.tsv", sep="\t").set_index("analysis")
T_NEW = pd.read_csv(RES / "03_organ_matched_test/additional_traits.tsv", sep="\t")


def z_model(mask, outcome, perm):
    x = T_MODELS[(T_MODELS["mask"] == mask) & (T_MODELS.outcome == outcome) & (T_MODELS.permutation == perm)]
    return float(x.dz.iloc[0]) if len(x) else np.nan


def z_bias(mask, row):
    m = re.match(r"\s*(-?[\d.]+)", str(T_BIAS.loc[row, mask]))   # cells read "Z (p P)"
    return float(m.group(1)) if m else np.nan


def z_new(mask, test, perm="free"):
    x = T_NEW[(T_NEW["mask"] == mask) & (T_NEW.test == test) & (T_NEW.permutation == perm)]
    return float(x.z_perm.iloc[0]) if len(x) else np.nan


def z_tertile(mask, k):
    return float(T_MODELS[(T_MODELS["mask"] == mask) & T_MODELS.permutation.str.contains(f"tertile {k}")].dz.iloc[0])


S = "stratified LOEUF x CDS x carriers"
rows = [
    ("Main analysis (N1)", lambda m: z_model(m, "z2_cap50 (main)", "free")),
    ("Stratified permutation (N1s)", lambda m: z_model(m, "z2_cap50 (main)", S)),
    ("Effect size |z|/√n (N1s)", lambda m: z_model(m, "abs_z_per_sqrt_carriers", S)),
    ("Carriers, lowest tertile", lambda m: z_tertile(m, 1)),
    ("Carriers, middle tertile", lambda m: z_tertile(m, 2)),
    ("Carriers, highest tertile", lambda m: z_tertile(m, 3)),
    ("z² not capped", lambda m: z_model(m, "z2_uncapped", "free")),
    ("One fixed trait per organ", lambda m: z_bias(m, "V1 fixed primary trait")),
    ("Synonymous signal subtracted", lambda m: z_bias(m, "V3 locus-adjusted") if m != "syn" else np.nan),
    ("Top 10 genes removed", lambda m: z_bias(m, "V2 without top 10")),
    ("Top 25 genes removed", lambda m: z_bias(m, "V2 without top 25")),
    ("Top 50 genes removed", lambda m: z_bias(m, "V2 without top 50")),
    ("Organ threshold 0.1", lambda m: z_bias(m, "V5 frac>=0.1")),
    ("Organ threshold 0.5", lambda m: z_bias(m, "V5 frac>=0.5")),
    ("40 new traits (pre-specified)", lambda m: z_new(m, "T22.1 new traits")),
]
leave_one_out = [k for k in T_BIAS.index if k.startswith("V4 without")]
axc = axes_mm(fig, 40, 146, 38, 58)
ax = axc
null_band(ax)
ys = np.arange(len(rows) + 1)
for j, (m, (c, mk, label)) in enumerate(VARIANT_CLASS.items()):
    off = (j - 1) * 0.26
    x = [f(m) for _, f in rows]
    for (row_label, _), v in zip(rows, x):
        source.append(dict(panel="C", mask=m, analysis=row_label, value=v, quantity="Z_perm"))
    ax.scatter(x, ys[:-1] + off, s=8, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3, label=label)
    lv = [z_bias(m, k) for k in leave_one_out]
    source.append(dict(panel="C", mask=m, analysis="Leave one organ out (range over 6 organs)",
                       value=f"{np.nanmin(lv):.1f} to {np.nanmax(lv):.1f}", quantity="Z_perm"))
    ax.plot([np.nanmin(lv), np.nanmax(lv)], [ys[-1] + off] * 2, color=c, lw=1.3, solid_capstyle="round", zorder=3)
ax.set_yticks(ys, [lab for lab, _ in rows] + ["One organ left out"])
ax.invert_yaxis()
ax.set_ylim(len(ys) - 0.5, -0.8)
ax.set_xlabel("Organ-matched enrichment\n(permutation Z)")
ax.set_xlim(-2.5, 12.5)
ax.set_xticks([0, 5, 10])
ax.legend(loc="lower left", bbox_to_anchor=(-0.9, 1.0), ncol=3, borderaxespad=0.2, columnspacing=0.8)

# ---------- D each organ, all traits ----------
PO = pd.read_csv(RES / "03_organ_matched_test/enrichment_per_organ.tsv", sep="\t")
PO = PO[PO.genes == "all genes"]
plof = PO[PO["mask"] == "plof"].set_index("organ")
mis = PO[PO["mask"] == "mislc"].set_index("organ")
organs = list(plof.sort_values("dz", ascending=False).index)
axd = axes_mm(fig, 117, 146, 30, 58)
ax = axd
null_band(ax)
y = np.arange(len(organs))
ax.hlines(y, [min(plof.dz[o], mis.dz[o]) for o in organs], [max(plof.dz[o], mis.dz[o]) for o in organs], color="#e4e3df",
          lw=1.2, zorder=2)
for m, T in (("plof", plof), ("mislc", mis)):
    c, mk, label = VARIANT_CLASS[m]
    ax.scatter([T.dz[o] for o in organs], y, s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3, label=label)
    for o in organs:
        source.append(dict(panel="D", mask=m, organ=o, genes=int(T.n_genes_in_organ[o]), value=T.dz[o], delta=T.delta[o],
                           ci_low=T.ci_low[o], ci_high=T.ci_high[o], p_perm=T.p[o], quantity="Z_perm (N1), all traits of the organ"))
ax.set_yticks(y, [f"{ORG[o]} ({int(plof.n_genes_in_organ[o]):,})" for o in organs])
ax.invert_yaxis()
ax.set_xlabel("Enrichment per organ\n(permutation Z)")
ax.set_xlim(-2.5, 13.0)
ax.set_xticks([0, 5, 10])

panel_letters(fig, [[(axa, "a"), (axb[0], "b")], [(axc, "c"), (axd, "d")]])
write_source_data(source, "fig1")
save(fig, "fig1")
