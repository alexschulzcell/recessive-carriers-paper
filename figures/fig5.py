"""Figure 5. Associations are strongest for genes expressed specifically in the cell type that makes the organ's main
product, and heterozygous yeast deletion strains are sensitive in the conditions of the homozygous strain.

A  Carrier association by tertile of organ specificity (08_cell_type_specificity/main_product_specificity_by_organ.tsv).
B  The four pre-specified definitions in UK Biobank and the two successful ones in Genes & Health
   (08_cell_type_specificity/main_product_genes.tsv; 05_replication/genes_and_health_burden.tsv).
C  Tissue against the pre-specified cell type for each organ (main_product_specificity_by_organ.tsv,
   main_product_cell_type_summary.tsv).
D  Specificity and direction: post hoc in UK Biobank, pre-specified replication in Genes & Health
   (specificity_and_direction.tsv, specificity_and_direction_genes_and_health.tsv).
E  Yeast, Hoepfner et al.: heterozygous strains in the conditions of the homozygous strain against the permutation null
   (09_yeast/hoepfner.tsv). All yeast analyses: Figure S5.
Source data: figures/source_data/fig5.tsv.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from style import (AQUA, BLUE, COHORT_COLOR, GRID, INK, INK2, MM, MUTED, NULLBAND, ORGAN_LABEL, RES, SURF, VARIANT_CLASS, W2,
                   apply_style, axes_mm, p_text, panel_letters, save, write_source_data)


def read(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


BY_ORGAN = read("08_cell_type_specificity/main_product_specificity_by_organ.tsv")
CELL = read("08_cell_type_specificity/main_product_cell_type_summary.tsv")
ROUTES = read("08_cell_type_specificity/main_product_genes.tsv")
GH = read("05_replication/genes_and_health_burden.tsv").set_index(["test", "set"])
SPEC_UKB = read("08_cell_type_specificity/specificity_and_direction.tsv").set_index("analysis")
SPEC_GH = read("08_cell_type_specificity/specificity_and_direction_genes_and_health.tsv").set_index("mask")
YEAST = read("09_yeast/hoepfner.tsv").set_index("test").loc["primary"]
CELL_TYPE = {"blood": "erythroid/MK", "glucose": "β cell", "immune": "leukocyte", "circulatory": "cardiomyocyte", "liver": "hepatocyte",
             "lipids": "hepatocyte", "lung": "pneumocyte", "muscle": "myocyte", "nervous": "neuron", "kidney": "tubule cell"}
source = []

apply_style()
fig = plt.figure(figsize=(W2, 150 * MM))
R1, R2 = 12, 92

# ---------- A gradient over specificity tertiles ----------
axa = axes_mm(fig, 15, R1, 30, 46)
ax = axa
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
for m in ("plof", "mislc"):
    c, mk, lab = VARIANT_CLASS[m]
    g = BY_ORGAN[(BY_ORGAN["mask"] == m) & (BY_ORGAN.analysis == "mean value per tertile of organ specificity")].sort_values("group")
    v = g.value.round(3).values      # as reported (three decimals)
    ax.plot([1, 2, 3], v, color=c, lw=0.9, marker=mk, ms=3.2, mec=SURF, mew=0.3, label=lab, zorder=3)
    ax.text(3.12, v[2], f"{v[2]:.2f}", fontsize=5, color=c, va="center", ha="left")
    source += [dict(panel="A", mask=m, group=f"tertile {t}", value=x, n=n) for t, x, n in zip(g.group, g.value, g.n)]
ax.set_xticks([1, 2, 3], ["Low", "Mid", "High"])
ax.set_xlim(0.7, 3.65)
ax.set_xlabel("Organ specificity of\nexpression (tertile)")
ax.set_ylabel("Association with organ traits\n(mean centered z²)")
ax.set_ylim(-0.15, 0.62)
ax.legend(loc="upper left", fontsize=5, handlelength=1.4, borderaxespad=0.1)

# ---------- B the pre-specified definitions ----------
axf = axes_mm(fig, 70, R1, 34, 46)
ax = axf
U = ROUTES[ROUTES.analysis == "primary"].set_index(["bset", "route"])
rows =[("UKB", "W1", "Product (GO)", {m: U.loc[(m, "W1"), "p"] for m in ("plof", "mislc")}, True),
        ("UKB", "W2a", "Expression", {m: U.loc[(m, "W2a"), "p"] for m in ("plof", "mislc")}, False),
        ("UKB", "W2b", "Specificity", {m: U.loc[(m, "W2b"), "p"] for m in ("plof", "mislc")}, True),
        ("UKB", "W3", "Product & expr.", {m: U.loc[(m, "W3"), "p"] for m in ("plof", "mislc")}, False),
        ("G&H", "W1", "Product (GO)", {"plof": GH.loc[("T3_W1", "plof"), "p"], "mislc": GH.loc[("T3_W1", "mis"), "p"]}, True),
        ("G&H", "W2b", "Specificity", {"plof": GH.loc[("T3_W2b", "plof"), "p"], "mislc": GH.loc[("T3_W2b", "mis"), "p"]}, True)]
ypos = [0, 1, 2, 3, 4.6, 5.6]
ax.axvspan(0, -np.log10(0.05), color=NULLBAND, lw=0, zorder=0)
ax.axvline(-np.log10(0.0125), color=MUTED, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
ax.text(-np.log10(0.0125) + 0.06, -0.95, "α = 0.0125", fontsize=5, color=MUTED, ha="left", va="center")
ax.text(0.1, -0.95, "P > 0.05", fontsize=5, color=MUTED, ha="left", va="center")
for j, m in enumerate(("plof", "mislc")):
    c, mk, lab = VARIANT_CLASS[m]
    for (cohort, w, label, ps, ok), yy in zip(rows, ypos):
        ax.scatter(-np.log10(ps[m]), yy + (j - 0.5) * 0.32, s=9, marker=mk, color=c if ok else SURF, edgecolor=c, lw=0.5 if not ok else 0.3,
                   zorder=3, label=lab if (yy == 0) else None)
        source.append(dict(panel="B", cohort=cohort, definition=w, mask=m, p=ps[m], criterion_met=ok))
ax.set_yticks(ypos, [label for _, _, label, _, _ in rows])
for t, (_, _, _, _, ok) in zip(ax.get_yticklabels(), rows):
    if not ok:
        t.set_color(MUTED)
ax.set_ylim(6.1, -1.5)
ax.set_xlim(0, 4.3)
ax.set_xlabel("Test of definition, −log$_{10}$ P")
for (y0, y1, t) in [(-0.3, 3.3, "UKB"), (4.3, 5.9, "G&H")]:
    ax.plot([4.45, 4.45], [y0, y1], color=INK2, lw=0.6, clip_on=False)
    ax.text(4.6, (y0 + y1) / 2, t, rotation=90, ha="left", va="center", fontsize=5.2, color=INK2)
ax.scatter([], [], s=9, marker="o", facecolor=SURF, edgecolor=MUTED, lw=0.5, label="Criterion not met")
ax.legend(loc="lower left", bbox_to_anchor=(-0.45, 1.0), ncol=3, fontsize=5, borderaxespad=0.2, columnspacing=0.8)

# ---------- C tissue against cell type ----------
tissue = BY_ORGAN[(BY_ORGAN["mask"] == "plof") & (BY_ORGAN.analysis == "W2b: members minus nonmembers, per organ")].set_index("group")
cell = CELL[(CELL["mask"] == "plof") & (CELL.analysis == "W4: members minus nonmembers, per organ")].set_index("group")
tissue_v = tissue.value.round(2)          # as reported (two decimals)
cell_v = cell.value.round(2)
organs = sorted(cell.index, key=lambda o: -cell_v[o])
axb = axes_mm(fig, 134, R1, 41, 46)
ax = axb
ax.axvline(0, color=MUTED, lw=0.5, zorder=1)
yb = np.arange(len(organs))
for i, o in enumerate(organs):
    ax.annotate("", xy=(cell_v[o], i + 0.17), xytext=(tissue_v[o], i - 0.17),
                arrowprops=dict(arrowstyle="-|>", color=GRID if o != "liver" else INK2, lw=0.8, mutation_scale=4, shrinkA=2, shrinkB=2.5),
                zorder=2)
    source.append(dict(panel="C", organ=o, cell_type=CELL_TYPE[o], tissue_difference=tissue.value[o], cell_type_difference=cell.value[o],
                       n_genes=int(cell.n[o])))
ax.scatter([tissue_v[o] for o in organs], yb - 0.17, s=20, marker="o", facecolor=SURF, edgecolor=BLUE, lw=0.6, zorder=3, label="Tissue (bulk)")
ax.scatter([cell_v[o] for o in organs], yb + 0.17, s=6, marker="o", color=BLUE, edgecolor="none", lw=0, zorder=4,
           label="Main cell type (single cell)")
ax.set_yticks(yb, [f"{ORGAN_LABEL[o]} ({int(cell.n[o])})" for o in organs])
ax.set_ylim(len(organs) + 2.1, -0.7)
ax.set_xlim(-3.4, 4.7)
ax.set_xlabel("Specific vs nonspecific genes,\npLoF association (Δ z²)")
ax.text(1.32, organs.index("liver"), f"{tissue_v['liver']:+.2f} → {cell_v['liver']:+.2f}".replace("-", "−"), fontsize=5, color=INK2,
        va="center", ha="left")
ax.axhline(len(organs) - 0.4, color=GRID, lw=0.6, zorder=0)
overall = CELL[CELL.analysis == "W4: members minus nonmembers, all organs"].set_index("mask")
ax.text(-3.3, len(organs) + 0.85, f"All organs: pLoF {overall.value['plof']:+.2f}, {p_text(overall.p['plof'])}\n"
        f"missense {overall.value['mislc']:+.2f}, {p_text(overall.p['mislc'])}", fontsize=5, color=INK2, ha="left", va="center",
        linespacing=1.15, bbox=dict(boxstyle="square,pad=0.1", fc=SURF, ec="none"), zorder=4)
ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=5, borderaxespad=0.2, columnspacing=0.8)

# ---------- D direction by specificity ----------
axc = axes_mm(fig, 16, R2, 44, 46)
ax = axc
ukb, ukb_syn = SPEC_UKB.loc["main: z_best |z|>2, without TET2"], SPEC_UKB.loc["synonymous (control) |z|>2, without TET2"]
gh, gh_syn = SPEC_GH.loc["C_plof_mis"], SPEC_GH.loc["D_syn"]
cohorts = [("UKB", COHORT_COLOR["UKB"], ukb, ukb_syn), ("G&H", COHORT_COLOR["G&H"], gh, gh_syn)]
bw = 0.36
for k, (lab, col, main, syn) in enumerate(cohorts):
    xs = np.arange(3) + (k - 0.5) * bw * 1.08
    v = [round(main[f"frac_t{t}"], 3) for t in (1, 2, 3)]
    s = [round(syn[f"frac_t{t}"], 2) for t in (1, 2, 3)]
    n = [int(main[f"n_t{t}"]) for t in (1, 2, 3)]
    ax.bar(xs, v, width=bw, color=col, alpha=0.85 if k == 0 else 0.9, lw=0, label=f"{lab} ({sum(n)} pairs)", zorder=2)
    ax.scatter(xs, s, marker="^", s=14, facecolor=SURF, edgecolor=INK, lw=0.7, zorder=4)
    source += [dict(panel="D", cohort=lab, group=f"tertile {t}", fraction=main[f"frac_t{t}"], n=main[f"n_t{t}"],
                    fraction_synonymous=syn[f"frac_t{t}"]) for t in (1, 2, 3)]
ax.axhline(0.5, color=MUTED, lw=0.5, ls=(0, (2, 1.5)), zorder=3)
ax.set_ylim(0.3, 0.86)
ax.set_xticks(range(3), ["Low", "Mid", "High"])
ax.set_xlabel("Organ specificity (tertile)")
ax.set_ylabel("Associations in expected\ndirection (fraction, |z| > 2)")
for k, (yb_, txt) in enumerate([(0.745, f"UKB {p_text(ukb.p_one_sided)}"), (0.81, f"G&H {p_text(round(gh.p_one_sided, 2))}")]):
    x0, x1 = 0 + (k - 0.5) * bw * 1.08, 2 + (k - 0.5) * bw * 1.08     # bracket highest vs lowest tertile
    ax.plot([x0, x0, x1, x1], [yb_ - 0.015, yb_, yb_, yb_ - 0.015], color=INK2, lw=0.5)
    ax.text((x0 + x1) / 2, yb_ + 0.005, txt, fontsize=5, ha="center", va="bottom", color=INK2)
hc, lc = ax.get_legend_handles_labels()
hc.append(Line2D([], [], ls="none", marker="^", ms=3.6, mfc=SURF, mec=INK, mew=0.7))
lc.append("Synonymous")
ax.legend(hc, lc, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5, borderaxespad=0.2, columnspacing=0.6, handlelength=0.9)
ax.text(1.0, 1.24, "post hoc", transform=ax.transAxes, fontsize=7, color=MUTED, style="italic", ha="right", va="bottom")

# ---------- E yeast (Hoepfner et al.) ----------
t1 = dict(obs=YEAST.t1, null=YEAST.t1_perm_mean, sd=YEAST.t1_perm_sd, z=YEAST.t1_z, p=YEAST.p1)
t2 = dict(obs=YEAST.t2, null=YEAST.t2_perm_mean, p=YEAST.p2)
axe1 = axes_mm(fig, 101, R2, 20, 46)
axe2 = axes_mm(fig, 150, R2, 20, 46)
for ax, value, ylab, ylim, fmt in [(axe1, t1, "HIP sensitivity in the\ngene's conditions (z)", (-0.03, 0.45), "+{:.3f}"),
                                   (axe2, t2, "Conditions with HIP\nalso sensitive (fraction)", (0.45, 0.65), "{:.3f}")]:
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(*ylim)
    if "sd" in value:
        ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
        ax.errorbar([1], [value["null"]], yerr=[value["sd"]], fmt="D", ms=2.8, color=MUTED, mec=MUTED, elinewidth=0.6, capsize=1.5, zorder=3)
    else:
        ax.axhline(0.5, color=MUTED, lw=0.5, ls=(0, (2, 2)), zorder=1)
        ax.plot([1], [value["null"]], "D", ms=2.8, color=MUTED, zorder=3)
    ax.plot([0], [value["obs"]], "o", ms=4.2, color=AQUA, mec=SURF, mew=0.4, zorder=4)
    ax.text(0, value["obs"] + (ylim[1] - ylim[0]) * 0.035, fmt.format(value["obs"]), ha="center", va="bottom", color=INK)
    ax.set_xticks([0, 1], ["Obs.", "Null"])
    ax.set_ylabel(ylab, labelpad=2)
    ax.tick_params(axis="x", length=0)
    ax.text(0.98, 0.62, p_text(value["p"]), transform=ax.transAxes, color=INK2, ha="right", va="center")
    source.append(dict(panel="E", quantity=ylab.replace("\n", " "), observed=value["obs"], null_mean=value["null"],
                       null_sd=value.get("sd", np.nan), z_perm=value.get("z", np.nan), p_perm=value["p"]))
axe1.text(0.0, 1.03, "Yeast, Hoepfner et al.", transform=axe1.transAxes, ha="left", va="bottom", color=INK2)

panel_letters(fig, [[(axa, "a"), (axf, "b"), (axb, "c")], [(axc, "d"), (axe1, "e")]])
write_source_data(source, "fig5")
save(fig, "fig5")
