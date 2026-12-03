"""Figure 2. Carrier associations agree in direction with the trait change of the recessive disease.

A  Expected direction from HPO terms (04_direction_test/direction_map_summary.tsv).
B  Height: centered pLoF z of each gene, genes of tall-stature and of short-stature disorders. Labels by a fixed rule:
   the three genes with the largest |centered z| in each group, whatever their sign. Mean with 95% bootstrap CI
   (04_direction_test/direction_gene_values.tsv, traits_with_both_directions.tsv).
C  Other traits with genes of both directions: mean centered z with 95% bootstrap CI per direction and one-sided P of
   the contrast (traits_with_both_directions.tsv).
D  Test 2 under the null models N2, N2s and N2w and the sensitivity analyses, as permutation Z
   (04_direction_test/direction_models.tsv, direction_by_gene_tests.tsv).
E  NPR3 (height): patients, heterozygous parents of patients and UK Biobank carriers; SLC22A12 (serum urate): patients and
   UK Biobank carriers (07_effect_size/dominance_coefficient.tsv).
Source data: figures/source_data/fig2.tsv.
"""
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.transforms import blended_transform_factory

from style import (INK, INK2, MM, MUTED, RES, SURF, TRAIT_LABEL, VARIANT_CLASS, VIOLET, W2, apply_style, arrow, axes_mm,
                   box, null_band, panel_letters, save, schema_axes, write_source_data)

UP, DOWN = (VIOLET, "^"), (INK, "v")      # disease increases / decreases the trait
G = pd.read_csv(RES / "04_direction_test/direction_gene_values.tsv", sep="\t")
CONTRAST = pd.read_csv(RES / "04_direction_test/traits_with_both_directions.tsv", sep="\t")
CONTRAST = CONTRAST[CONTRAST.variant_class == "pLoF"].set_index("trait")
SUMMARY = pd.read_csv(RES / "04_direction_test/direction_map_summary.tsv", sep="\t", index_col=0).value
TESTS = pd.read_csv(RES / "04_direction_test/direction_by_gene_tests.tsv", sep="\t")
MODELS = pd.read_csv(RES / "04_direction_test/direction_models.tsv", sep="\t")
source = []
LABEL = dict(TRAIT_LABEL, sitheight="Sitting height", ebmd="Heel BMD", chol="Cholesterol", glucose="Glucose", wbc="WBC")

apply_style()
fig = plt.figure(figsize=(W2, 170 * MM))

# ---------- A expected direction ----------
axa = schema_axes(axes_mm(fig, 0.5, 6, 50, 84))
n_pairs = len(G)
n_bidirectional = len(SUMMARY["bidirectional_traits"].split(","))
steps = [(f"{int(SUMMARY['n_terms'])} HPO terms with a direction", f"{int(SUMMARY['n_terms_with_descendants'])} including descendant terms"),
         (f"{int(SUMMARY['n_genes_with_direction']):,} of {int(SUMMARY['n_recessive_genes']):,} recessive genes",
          "≥ 1 term; conflicting pairs removed"),
         (f"{n_pairs:,} gene–trait pairs", "expected direction +1 or −1"),
         (f"{n_bidirectional} traits with genes of both directions", "tested within each trait")]
BH, BG = 0.15, 0.06
for k, (t, s_) in enumerate(steps):
    y = 0.97 - BH - k * (BH + BG)
    box(axa, 0.0, y, 1.0, BH, t, subtitle=s_)
    if k < len(steps) - 1:
        arrow(axa, (0.5, y - 0.008), (0.5, y - BG + 0.008))
y_legend = 0.97 - 4 * BH - 3 * BG - 0.07
for k, ((c, mk), label) in enumerate([(UP, "Disease increases the trait"), (DOWN, "Disease decreases the trait")]):
    axa.scatter([0.035], [y_legend - k * 0.07], s=12, marker=mk, color=c, edgecolor=SURF, lw=0.3, clip_on=False)
    axa.text(0.08, y_legend - k * 0.07, label, fontsize=7, va="center")

# ---------- B height ----------
axb = axes_mm(fig, 65, 8, 35, 62)
ax = axb
H = G[(G.trait == "height") & G.z_centred_plof.notna()]
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
rng = np.random.default_rng(1)          # horizontal jitter of the display only
for x0, sign, (c, mk) in [(0, +1, UP), (1, -1, DOWN)]:
    d = H[H.expected_direction == sign].reset_index(drop=True)
    v = d.z_centred_plof.values
    vp = ax.violinplot([v], positions=[x0], widths=0.75, showextrema=False)
    for b in vp["bodies"]:
        b.set_facecolor(c)
        b.set_alpha(0.12)
        b.set_edgecolor("none")
    jx = x0 + rng.uniform(-0.17, 0.17, len(v))
    top = np.argsort(-np.abs(v))[:3]       # fixed rule: three largest |centered z|, any sign
    hi = np.zeros(len(v), bool)
    hi[top] = True
    ax.scatter(jx[~hi], v[~hi], s=2.2 if len(v) > 50 else 7, marker=mk, color=c, alpha=0.45 if len(v) > 50 else 0.75, lw=0, zorder=3)
    ax.scatter(jx[hi], v[hi], s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=4)
    key = "increase" if sign > 0 else "decrease"
    m, lo, hi_ = (CONTRAST.loc["height", f"mean_{key}"], CONTRAST.loc["height", f"ci_{key}_low"],
                  CONTRAST.loc["height", f"ci_{key}_high"])
    ax.plot([x0 + 0.33, x0 + 0.33], [lo, hi_], color=c, lw=1.0, zorder=5)
    ax.scatter([x0 + 0.33], [m], s=14, marker="o", color=c, edgecolor=SURF, lw=0.4, zorder=6)
    for g, z_ in zip(d.symbol, v):
        source.append(dict(panel="B", trait="height", expected_direction=sign, symbol=g, centred_z_plof=z_, labeled=g in set(d.symbol[top])))
    source.append(dict(panel="B", trait="height", expected_direction=sign, symbol="MEAN", centred_z_plof=m, ci_low=lo, ci_high=hi_))
    pos = sorted([(d.symbol[i], jx[i], v[i]) for i in top], key=lambda q: -q[2])
    ly = [q[2] for q in pos]
    for k in range(1, len(ly)):
        ly[k] = min(ly[k], ly[k - 1] - 0.95)
    for (g, xx, yy), yl in zip(pos, ly):
        ax.annotate(g, (xx, yy), xytext=(x0 - 0.40, yl), fontsize=7, style="italic", color=INK2, va="center", ha="right",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.3, shrinkA=0.5, shrinkB=1.5))
p = CONTRAST.loc["height", "p_one_sided"]
n_up, n_down = int(CONTRAST.loc["height", "n_increase"]), int(CONTRAST.loc["height", "n_decrease"])
ax.set_xticks([0, 1], [f"Tall\nstature\n({n_up})", f"Short\nstature\n({n_down})"])
ax.set_xlim(-1.05, 1.55)
ax.set_ylim(-7.8, 7.8)
ax.set_ylabel("Height association of carriers\n(centered z, pLoF)")
ax.tick_params(axis="x", length=0)
ax.text(0.5, 7.6, "P < 0.001" if p < 0.001 else f"P = {p:.3f}", fontsize=7, ha="center", va="top", color=INK2)

# ---------- C other traits with genes of both directions ----------
axc = axes_mm(fig, 137, 8, 22, 62)
ax = axc
traits = ["sitheight", "urate", "chol", "ldl", "glucose", "wbc", "mcv", "plt", "ebmd", "phosphate"]
ax.axvline(0, color=MUTED, lw=0.5, zorder=1)
labels = []
trc = blended_transform_factory(ax.transAxes, ax.transData)
for i, t in enumerate(traits):
    r = CONTRAST.loc[t]
    for sign, (c, mk), off, key in [(+1, UP, -0.17, "increase"), (-1, DOWN, 0.17, "decrease")]:
        m, lo, hi_ = r[f"mean_{key}"], r[f"ci_{key}_low"], r[f"ci_{key}_high"]
        ax.plot([lo, hi_], [i + off] * 2, color=c, lw=0.7, zorder=2, alpha=0.85)
        ax.scatter(m, i + off, s=13, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
        source.append(dict(panel="C", trait=t, expected_direction=sign, n_genes=int(r[f"n_{key}"]), mean=m, ci_low=lo, ci_high=hi_,
                           contrast=r.contrast, p_one_sided=r.p_one_sided))
    labels.append(f"{LABEL[t]} ({int(r.n_increase)}/{int(r.n_decrease)})")
    pv = r.p_one_sided
    ax.text(1.04, i, ("< 0.001" if pv < 0.001 else f"{pv:.3f}"), fontsize=7, color=INK2 if pv < 0.05 else MUTED,
            va="center", ha="left", transform=trc, clip_on=False)
ax.text(1.04, -0.85, "P", fontsize=7, style="italic", color=INK2, ha="left", va="center", transform=trc, clip_on=False)
ax.set_yticks(range(len(traits)), labels)
ax.invert_yaxis()
ax.set_ylim(len(traits) - 0.45, -1.2)
ax.set_xlim(-4.3, 2.4)
ax.set_xticks([-4, -2, 0, 2])
ax.set_xlabel("Mean centered z\n(95% CI, pLoF)")
ax.tick_params(axis="y", length=0)


# ---------- D direction test ----------
def z_model(mask, outcome, traits, perm):
    x = MODELS[(MODELS["mask"] == mask) & (MODELS.outcome == outcome) & (MODELS.traits == traits) & (MODELS.permutation == perm)]
    return float(x.dz.iloc[0]) if len(x) else np.nan


def z_without_top(mask, k):
    x = TESTS[(TESTS.set == mask) & (TESTS.analysis == f"without top {k} genes")]
    return float(x.dz.iloc[0]) if len(x) else np.nan


rows = [("All pairs (N2)", lambda m: z_model(m, "signed_z (main)", "all", "rows")),
        ("Stratified (N2s)", lambda m: z_model(m, "signed_z (main)", "all", "stratified")),
        ("Effect size z/√n (N2s)", lambda m: z_model(m, "signed_z_per_sqrt_carriers", "all", "stratified")),
        ("Synonymous z as covariate", lambda m: z_model(m, "signed_z adjusted for synonymous z", "all", "rows")),
        ("Top 10 genes removed", lambda m: z_without_top(m, 10)),
        ("Top 25 genes removed", lambda m: z_without_top(m, 25)),
        ("11 traits, within trait (N2w)", lambda m: z_model(m, "signed_z (main)", "11 bidirectional", "within-trait"))]
axd = axes_mm(fig, 40, 104, 32, 52)
ax = axd
null_band(ax)
ys = np.arange(len(rows))
for j, (m, (c, mk, label)) in enumerate(VARIANT_CLASS.items()):
    off = (j - 1) * 0.24
    x = [f(m) for _, f in rows]
    for (row_label, _), v in zip(rows, x):
        source.append(dict(panel="D", mask=m, analysis=row_label, value=v, quantity="Z_perm"))
    ax.scatter(x, ys + off, s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3, label=label)
ax.set_yticks(ys, [lab for lab, _ in rows])
ax.invert_yaxis()
ax.set_ylim(len(ys) - 0.5, -0.7)
ax.set_xlim(-2.5, 7.0)
ax.set_xticks([0, 3, 6])
ax.set_xlabel("Direction test\n(permutation Z)")
ax.legend(loc="lower left", bbox_to_anchor=(-1.1, 1.0), ncol=3, borderaxespad=0.2, columnspacing=0.8)
ax.tick_params(axis="y", length=0)

# ---------- E NPR3 (height) and SLC22A12 (urate) ----------
DOM = pd.read_csv(RES / "07_effect_size/dominance_coefficient.tsv", sep="\t")
hd = DOM.query("symbol == 'NPR3' and trait == 'height'").iloc[0]
patients = [float(x) for x in re.findall(r"\+([\d.]+)", hd.quotation.split("…")[0])]          # single values quoted in the source
parents = [float(x) for x in re.findall(r"\+([\d.]+) SDS", hd.quotation.split("…", 1)[1])]
assert abs(np.mean(patients) - hd.sds_patients) < 0.01 and abs(np.mean(parents) - hd.het_literature_mean) < 0.01
SD_CM = 9.3   # SD of adult height in UK Biobank, cm
axe = axes_mm(fig, 104, 104, 32, 52)
ax = axe
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
groups = [(patients, hd.sds_patients, f"Patients\n({int(hd.patients_n)})"),
          (parents, hd.het_literature_mean, f"Parents\n({int(hd.het_n)})"),
          ([], hd.b_het, "UKB\ncarriers")]
c, mk = UP
for x0, (single, m, label) in enumerate(groups):
    if single:
        ax.scatter(x0 + np.linspace(-0.12, 0.12, len(single)), single, s=5, marker=mk, color=c, alpha=0.4, lw=0, zorder=2)
    ax.scatter([x0], [m], s=20, marker=mk, color=c, edgecolor=SURF, lw=0.4, zorder=3)
    source.append(dict(panel="E", symbol="NPR3", trait="height", group=label.replace("\n", " "), mean_sd=m,
                       single_values=";".join(f"{e:.2f}" for e in single),
                       source="literature table of patient values (PMID 35233476)" if single else "AstraZeneca PheWAS burden estimate"))
ax.text(0.2, hd.sds_patients, f"+{hd.sds_patients:.2f}", fontsize=7, color=c, va="center", ha="left", fontweight="bold")
ax.text(0.8, hd.het_literature_mean, f"+{hd.het_literature_mean:.2f}", fontsize=7, color=c, va="center", ha="right", fontweight="bold")
ax.text(2.0, hd.b_het + 0.25, f"+{hd.b_het:.2f}\n(≈ {hd.b_het * SD_CM:.1f} cm)", fontsize=7, color=c, va="bottom", ha="center",
        fontweight="bold")
ax.set_xticks(range(3), [g[2] for g in groups])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, 2.6)
ax.set_ylim(-0.4, 4.6)
ax.set_ylabel("Height (SD units)")
ax.text(0.97, 0.98, "NPR3", transform=ax.transAxes, fontsize=7, style="italic", va="top", ha="right")

# SLC22A12: renal hypouricemia lowers serum urate. Patient SDS under the log-normal model, capped at -8 (Figure S2);
# all single patient values lie below the cap, so only the mean is shown.
ud = DOM.query("symbol == 'SLC22A12' and trait == 'urate'").iloc[0]
assert ud.sds_patients <= -8 + 1e-9 and ud.het_source == "AZ"
axe2 = axes_mm(fig, 153, 104, 21, 52)
ax = axe2
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
c, mk = DOWN
ugroups = [(ud.sds_patients, f"Patients\n({int(ud.patients_n)})"), (ud.b_het, "UKB\ncarriers")]
for x0, (m, label) in enumerate(ugroups):
    ax.scatter([x0], [m], s=20, marker=mk, color=c, edgecolor=SURF, lw=0.4, zorder=3)
    source.append(dict(panel="E", symbol="SLC22A12", trait="urate", group=label.replace("\n", " "), mean_sd=m, single_values="",
                       source="literature patient values (PMID 36418091), SDS capped at -8" if x0 == 0
                       else "AstraZeneca PheWAS burden estimate"))
ax.text(0.2, ud.sds_patients, "≤ −8", fontsize=7, color=c, va="center", ha="left", fontweight="bold")
ax.text(1.0, ud.b_het - 0.6, f"−{abs(ud.b_het):.2f}", fontsize=7, color=c, va="top", ha="center", fontweight="bold")
ax.set_xticks(range(2), [g[1] for g in ugroups])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.5, 1.6)
ax.set_ylim(-9.2, 1.0)
ax.set_ylabel("Serum urate (SD units)")
ax.text(0.97, 0.98, "SLC22A12", transform=ax.transAxes, fontsize=7, style="italic", va="top", ha="right")

panel_letters(fig, [[(axa, "a"), (axb, "b"), (axc, "c")], [(axd, "d"), (axe, "e")]])
write_source_data(source, "fig2")
save(fig, "fig2")
