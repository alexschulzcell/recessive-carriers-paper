"""Figure S3. Pre-specified analyses without a detectable effect: mice, diagnoses and constraint.

A  IMPC knockout mice: fraction of lines with a phenotype in the system of the disease organ against other systems,
   heterozygous (pre-specified) and homozygous (positive control) (07_effect_size/mouse_knockouts.tsv).
B  ICD-10 diagnoses in Genebass: direction test (pre-specified), z² (secondary), leaving out one organ
   (07_effect_size/diagnoses.tsv).
C  Organ specificity predicting constraint (08_cell_type_specificity/specificity_and_constraint.tsv).
Source data: figures/source_data/figS3.tsv.
"""
import matplotlib.pyplot as plt
import pandas as pd

from style import (GRID, INK, INK2, MM, ORGAN_LABEL, RES, SURF, VARIANT_CLASS, W2, apply_style, null_band, panel_letters, save,
                   schema_axes, signed, write_source_data)

MOUSE = pd.read_csv(RES / "07_effect_size/mouse_knockouts.tsv", sep="\t").set_index("test")
DIAG = pd.read_csv(RES / "07_effect_size/diagnoses.tsv", sep="\t").set_index("test")
CONS = pd.read_csv(RES / "08_cell_type_specificity/specificity_and_constraint.tsv", sep="\t").set_index("test")
source = []

M = [("Heterozygous\n(pre-specified)", MOUSE.loc["heterozygote"]), ("Homozygous\n(positive control)", MOUSE.loc["homozygote"])]
B = [("Directed (pre-specified)", None, None)]
B += [(None, m, DIAG.loc[f"directional {m}"]) for m in ("plof", "mislc", "syn")]
B += [("Directionless (z², secondary)", None, None)]
B += [(None, m, DIAG.loc[f"z2 {m}"]) for m in ("plof", "mislc", "syn")]
B += [("Leave one organ out (directed, pLoF)", None, None)]
for o in ["blood", "immune", "liver", "lipids", "lung", "muscle", "nervous", "kidney", "skeletal", "circulatory", "glucose"]:
    B.append((None, "plof", DIAG.loc[f"without {o}"].rename(f"Without {ORGAN_LABEL[o].lower()}")))


def constraint(name):
    r = CONS.loc[name]
    return dict(n=int(r.n), dz=(r.coef - r.perm_mean) / r.perm_sd, p=r.p)


C = [("Tissue specificity → LOEUF (P1)", constraint("P1 tissue specificity -> -LOEUF"), True),
     ("Cell-type specificity → LOEUF", constraint("S1 cell type specificity -> -LOEUF"), False),
     ("Tissue specificity → $s_{het}$", constraint("S2 tissue specificity -> s_het (circular?)"), False),
     ("Tissue specificity → LoF obs/exp", constraint("S3 tissue specificity -> -obs/exp"), False)]
source += [dict(panel="A", analysis=lab.replace("\n", " "), fraction_matching=v.rate_matching, fraction_other=v.rate_other, z=v.dz, p=v.p)
           for lab, v in M]
source += [dict(panel="B", analysis=v.name, mask=m, z=v.dz, p=v.p, n=v.n) for g, m, v in B if g is None]
source += [dict(panel="C", analysis=lab, z=v["dz"], p=v["p"], n=v["n"]) for lab, v, _ in C]

apply_style()
fig = plt.figure(figsize=(W2 - 2 * MM, 165 * MM))
G0 = fig.add_gridspec(2, 1, height_ratios=[1.45, 0.55], hspace=0.38, left=0.0, right=0.98, top=0.93, bottom=0.08)
g = G0[0].subgridspec(1, 5, width_ratios=[11, 40, 14, 60, 40], wspace=0)
g2 = G0[1].subgridspec(1, 3, width_ratios=[62, 58, 45], wspace=0)

# ---------- A ----------
axa = fig.add_subplot(g[1])
ax = axa
for i, (lab, v) in enumerate(M):
    ax.bar(i - 0.18, v.rate_matching, width=0.34, color=INK, lw=0)
    ax.bar(i + 0.18, v.rate_other, width=0.34, color=GRID, lw=0)
    ax.text(i, max(v.rate_matching, v.rate_other) + 0.03, f"Z {signed(v.dz)}\nP = " + (f"{v.p:.3f}" if v.p >= 0.001 else f"{v.p:.4f}"),
            fontsize=5, ha="center", va="bottom")
ax.set_xticks([0, 1], [lab for lab, _ in M])
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, 0.5)
ax.set_ylabel("IMPC lines with a phenotype\nin the system (fraction)")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=INK, lw=0, label="Disease-organ system"),
                   plt.Rectangle((0, 0), 1, 1, fc=GRID, lw=0, label="Other systems")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=1, fontsize=5, borderaxespad=0.2)

# ---------- B ----------
axbl = schema_axes(fig.add_subplot(g[3]))
axb = fig.add_subplot(g[4])
ax = axb
n = len(B)
for a_ in (axbl, axb):
    a_.set_ylim(n - 0.5, -0.7)
null_band(ax)
for i, (group, m, v) in enumerate(B):
    if group:
        axbl.text(0.0, i, group, fontsize=5.4, fontweight="bold", va="center")
        continue
    c, mk, lab = VARIANT_CLASS[m]
    axbl.text(0.06, i, v.name if v.name.startswith("Without") else lab, fontsize=5.1, va="center")
    axbl.text(0.99, i, f"P = {v.p:.2f}", fontsize=5.0, va="center", ha="right", color=INK2)
    ax.scatter(v.dz, i, s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
ax.set_xlim(-3, 3.5)
ax.set_xticks([-2, 0, 2], ["−2", "0", "2"])
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("ICD-10 diagnoses of the affected\norgan, UKB carriers (Z)")

# ---------- C ----------
axc = fig.add_subplot(g2[1])
ax = axc
null_band(ax)
for i, (lab, v, main) in enumerate(C):
    ax.scatter(v["dz"], i, s=14 if main else 10, color=INK if main else INK2, zorder=3, lw=0)
    ax.text(1.04, i, f"P = {v['p']:.2f}", fontsize=5, va="center", ha="left", color=INK2, transform=ax.get_yaxis_transform())
ax.set_yticks(range(len(C)), [lab for lab, _, _ in C], fontsize=5.1)
ax.set_ylim(len(C) - 0.5, -0.6)
ax.set_xlim(-2.5, 3)
ax.set_xticks([-2, 0, 2], ["−2", "0", "2"])
ax.set_xlabel(f"Specificity predicting constraint,\n{C[0][1]['n']:,} genes outside skeleton (Z)")

panel_letters(fig, [[(axa, "a"), (axbl, "b")], [(axc, "c")]])
write_source_data(source, "figS3")
save(fig, "figS3")
