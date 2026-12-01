"""Figure S5. Heterozygous yeast deletion strains are sensitive in the conditions of the homozygous strain.

A  Human organ and yeast condition (schematic; PRAEREG_hefe.md).
B  Hoepfner et al.: observed against the permutation null (09_yeast/hoepfner.tsv).
C  Batch and barcode controls in Hoepfner et al. (hoepfner_batch_control.tsv).
D  Second screen, Hillenmeyer et al., with the measurement-day control (hillenmeyer.tsv, hillenmeyer_day_control.tsv).
E  Gene values in both screens (hillenmeyer_genes.tsv).
F  Yeast-human agreement at the gene level, UK Biobank pairs (05_replication/gene_level_consistency.tsv, rows P3), and
   the conservative yeast h from held-out batches (hoepfner_conservative_h.tsv).
Source data: figures/source_data/figS5.tsv.
"""
from decimal import ROUND_HALF_UP, Decimal

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from scipy.stats import spearmanr

from style import (AQUA, INK, INK2, MM, MUTED, RES, SURF, VIOLET, W2, alleles, apply_style, arrow, axes_mm, box, panel_letters,
                   save, schema_axes, write_source_data)


def read(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


def light(c, f):
    """Lighten colour c towards white (f = share of the colour)."""
    r = np.array(to_rgb(c))
    return tuple(1 - f * (1 - r))


def round2(x):
    """Rounded half up to two decimals (0.185 -> 0.19)."""
    return str(Decimal(str(x)).quantize(Decimal("0.01"), ROUND_HALF_UP))


def minus(s):
    return s.replace("-", "−")


HOEP = read("09_yeast/hoepfner.tsv").set_index("test").loc["primary"]
HILL = read("09_yeast/hillenmeyer.tsv").set_index("test").loc["primary"]
BATCH = read("09_yeast/hoepfner_batch_control.tsv").set_index("analysis")
DAY = read("09_yeast/hillenmeyer_day_control.tsv").set_index("analysis")
SPLITS = read("09_yeast/hoepfner_conservative_h.tsv")
J = read("09_yeast/hillenmeyer_genes.tsv").set_index("gene")
CONSISTENCY = read("05_replication/gene_level_consistency.tsv").set_index("test")

hoep_t1 = dict(obs=HOEP.t1, null=HOEP.t1_perm_mean, sd=HOEP.t1_perm_sd, z=HOEP.t1_z, p=HOEP.p1)
hoep_t2 = dict(obs=HOEP.t2, null=HOEP.t2_perm_mean, p=HOEP.p2)
hill_t1 = dict(n=int(HILL.cells), obs=HILL.r1, null=HILL.r1_perm_mean, sd=HILL.r1_perm_sd, z=HILL.r1_z)
hill_t2 = dict(obs=HILL.r2, null=HILL.r2_perm_mean, p=HILL.p2)


def control(T, key):
    r = T.loc[key]
    return dict(n=int(r.n), obs=r.observed, null=r.perm_mean, sd=r.perm_sd, z=r.z)


C = [("diagonal", "Same\nexperiment"), ("compound_other_batch", "Same\ncompound,\nother batch"),
     ("compound_same_batch", "Same\ncompound,\nother dose"), ("batch_other_compound", "Other\ncompound,\nsame batch")]
c_values = [control(BATCH, k) for k, _ in C]
D = [("same compound, other day", "Same\ncompound,\nother day"), ("same day, other compound", "Other\ncompound,\nsame day")]
d_values = [hill_t1] + [control(DAY, k) for k, _ in D]
d_labels = ["Same\ncompound"] + [lab for _, lab in D]
h_splits = list(SPLITS.h)
rho_e = spearmanr(J.hoepfner, J.hillenmeyer)

source = [dict(panel="B", quantity="HIP sensitivity in disease conditions", observed=hoep_t1["obs"], null_mean=hoep_t1["null"],
               null_sd=hoep_t1["sd"], z=hoep_t1["z"], p=hoep_t1["p"]),
          dict(panel="B", quantity="fraction of disease conditions with HIP also sensitive", observed=hoep_t2["obs"],
               null_mean=hoep_t2["null"], p=hoep_t2["p"])]
source += [dict(panel="C", quantity=k, observed=v["obs"], null_mean=v["null"], null_sd=v["sd"], z=v["z"], n=v["n"]) for (k, _), v in zip(C, c_values)]
source += [dict(panel="D", quantity=k, observed=v["obs"], null_mean=v["null"], null_sd=v["sd"], z=v["z"], n=v["n"])
           for k, v in zip(["same compound"] + [k for k, _ in D], d_values)]
source.append(dict(panel="E", quantity="Spearman rho of gene values", observed=rho_e.correlation, p=rho_e.pvalue, n=len(J)))
source += [dict(panel="F", quantity=k, observed=CONSISTENCY.loc[k, "stat"], n=CONSISTENCY.loc[k, "n"], p=CONSISTENCY.loc[k, "p"])
           for k in ("P3 Hoepfner-UKB", "P3 Hillenmeyer-UKB")]
source += [dict(panel="F", quantity=f"yeast h, batch split {r.split}", observed=r.h) for r in SPLITS.itertuples()]

# ---------- layout ----------
apply_style()
fig = plt.figure(figsize=(W2, 222 * MM))
R1, R2, R3 = 8, 84, 165   # top edges of the three rows (mm)

# ---------- A schematic ----------
axa = schema_axes(axes_mm(fig, 1, R1, 84, 60))
bw = 0.44
columns = [(0.0, "Human", [("Patient", "0 functional copies", 0), ("Carrier", "1 functional copy", 1)],
            ("Disease organ", "Traits of the organ\naffected in patients"),
            ("Organ-matched test", "Cohort data; LD and\nselection possible"), "carrier"),
           (0.56, "Yeast", [("HOP", "Homozygous deletion", 0), ("HIP", "Heterozygous deletion", 1)],
            ("Disease conditions", "Compound × dose with\nHOP score ≤ −3"),
            ("Condition-matched test", "Same background,\ndefined null alleles"), "HIP")]
Y_G = (0.865, 0.745)               # genotype rows
B1, B2, BH = 0.405, 0.075, 0.205   # boxes (lower edge), height
for x0, header, strains, k1, k2, who in columns:
    axa.text(x0 + bw / 2, 0.985, header, fontsize=6.2, fontweight="bold", ha="center", va="top")
    for y, (lab, sub, n_ok) in zip(Y_G, strains):
        alleles(axa, x0 + 0.03, y, n_ok, b=0.026, h=0.072, gap=0.014)
        axa.text(x0 + 0.115, y + 0.016, lab, fontsize=5.8, va="center", ha="left")
        axa.text(x0 + 0.115, y - 0.022, sub, fontsize=5.0, color=INK2, va="center", ha="left")
    box(axa, x0, B1, bw, BH, *k1)
    box(axa, x0, B2, bw, BH, *k2)
    xm = x0 + bw / 2
    arrow(axa, (xm, 0.69), (xm, B1 + BH + 0.012))
    axa.text(xm + 0.025, (0.69 + B1 + BH) / 2 + 0.004, "defines", fontsize=5.0, color=INK2, va="center", ha="left")
    arrow(axa, (xm, B1 - 0.012), (xm, B2 + BH + 0.012))
    axa.text(xm + 0.025, (B1 + B2 + BH) / 2, f"{who} measured\nthere", fontsize=5.0, color=INK2, va="center", ha="left", linespacing=1.1)
for y in (B1 + BH / 2, B2 + BH / 2):     # analogy arrows between the columns
    arrow(axa, (bw + 0.018, y), (0.56 - 0.018, y), style="<|-|>", head=4.0)

# ---------- B Hoepfner observed against null ----------
axb1 = axes_mm(fig, 103, R1 + 2, 22, 52)
axb2 = axes_mm(fig, 151, R1 + 2, 22, 52)
for ax, value, ylab, ylim, fmt in [(axb1, hoep_t1, "Mean HIP sensitivity in\ndisease conditions (z)", (-0.03, 0.45), "+{:.3f}"),
                                   (axb2, hoep_t2, "Disease conditions with\nHIP also sensitive (fraction)", (0.45, 0.65), "{:.3f}")]:
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(*ylim)
    if "sd" in value:
        ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
        ax.errorbar([1], [value["null"]], yerr=[value["sd"]], fmt="D", ms=2.8, color=MUTED, mec=MUTED, elinewidth=0.6, capsize=1.5, zorder=3)
    else:
        ax.axhline(0.5, color=MUTED, lw=0.5, ls=(0, (2, 2)), zorder=1)
        ax.plot([1], [value["null"]], "D", ms=2.8, color=MUTED, zorder=3)
    ax.plot([0], [value["obs"]], "o", ms=4.2, color=AQUA, mec=SURF, mew=0.4, zorder=4)
    ax.text(0, value["obs"] + (ylim[1] - ylim[0]) * 0.035, fmt.format(value["obs"]), fontsize=5.2, ha="center", va="bottom", color=INK)
    ax.text(1.0, value["null"] + (ylim[1] - ylim[0]) * 0.04, fmt.format(value["null"]).replace("+0.000", "0.000").replace("-0.000", "0.000"),
            fontsize=5.0, ha="center", va="bottom", color=INK2)
    ax.set_xticks([0, 1], ["Obs.", "Null"], fontsize=5.5)
    ax.set_ylabel(ylab, fontsize=6, labelpad=2)
    ax.tick_params(axis="x", length=0)
xa = -0.3   # arrow from the null to the observed value, label beside it
arrow(axb1, (xa, hoep_t1["null"] + 0.012), (xa, hoep_t1["obs"] - 0.012), color=INK2, lw=0.5, head=4.0)
axb1.text(xa + 0.14, 0.20, f"Z +{hoep_t1['z']:.0f}\nP = {hoep_t1['p']:.3f}", fontsize=5.0, color=INK2, va="center", ha="left", linespacing=1.15)
axb2.text(0.5, 0.55, f"P = {hoep_t2['p']:.3f}", fontsize=5.0, color=INK2, ha="center", va="center")
axb2.set_yticks([0.45, 0.5, 0.55, 0.6, 0.65])

# ---------- C / D controls ----------
YL = (-0.06, 0.50)


def controls(ax, values, labels, color, shares, conservative=None, first_as_b=False):
    x = np.arange(len(values))
    ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
    for i, (v, f) in enumerate(zip(values, shares)):
        c = MUTED if f is None else light(color, f)
        ax.bar(i, v["obs"], width=0.62, color=c, lw=0, zorder=2)
        ax.errorbar([i + 0.42], [v["null"]], yerr=[v["sd"]], fmt="D", ms=2.0, color=MUTED, elinewidth=0.5, capsize=1.0, zorder=3)
        yt = max(v["obs"], 0) + 0.012
        z = f"Z {v['z']:+.1f}".replace("+0.0", "0.0").replace("-0.0", "0.0")
        if first_as_b and i == 0:    # same test as in B; the pre-specified Z (1,000 permutations) is shown there
            z = "(as in B)"
        ax.text(i, yt, minus(f"{v['obs']:+.3f}\n{z}"), fontsize=5.0, ha="center", va="bottom", color=INK, linespacing=1.1)
    ax.set_xticks(x, [f"{lab}\n({v['n']:,})" for lab, v in zip(labels, values)], fontsize=5.5, linespacing=1.1)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, len(values) - 0.35)
    ax.set_ylim(*YL)
    if conservative is not None:
        ax.text(conservative, -0.045, "conservative", fontsize=5.0, color=INK2, ha="center", va="center", style="italic")


def screen_label(ax, name, color, y=0.985):
    """Data-set label at the top right of the axis: coloured square and name."""
    t = ax.text(0.985, y, name, transform=ax.transAxes, fontsize=5.5, color=INK, ha="right", va="top")
    fig.canvas.draw()
    bb = t.get_window_extent().transformed(ax.transAxes.inverted())
    ax.plot([bb.x0 - 0.045], [(bb.y0 + bb.y1) / 2], "s", ms=3.6, color=color, transform=ax.transAxes, clip_on=False)
    return bb


axc = axes_mm(fig, 15, R2, 64, 50)
controls(axc, c_values, [lab for _, lab in C], AQUA, [1.0, 0.7, 0.45, None], conservative=1, first_as_b=True)
axc.set_ylabel("Mean HIP sensitivity (z, centered)")
bb = screen_label(axc, "Hoepfner 2014", AQUA)
axc.plot([], [], "D", ms=2.0, color=MUTED, label="Permutation null (mean ± SD)")
axc.legend(loc="upper right", bbox_to_anchor=(1.0, bb.y0 - 0.01), ncol=1, fontsize=5.5, borderaxespad=0.2, handletextpad=0.3, borderpad=0.1)

axd = axes_mm(fig, 106, R2, 58, 50)
controls(axd, d_values, d_labels, VIOLET, [1.0, 0.7, None])
axd.set_ylabel("Mean het sensitivity (z, centered)")
bb = screen_label(axd, "Hillenmeyer 2008", VIOLET)
axd.text(0.985, bb.y0 - 0.06, f"Het also sensitive:\n{hill_t2['obs']:.3f} vs perm. {hill_t2['null']:.3f}\nP = {hill_t2['p']:.3f}",
         transform=axd.transAxes, fontsize=5.0, color=INK2, ha="right", va="top", linespacing=1.15)

# ---------- E gene values in both screens ----------
axe = axes_mm(fig, 15, R3, 44, 44)
lim = (-2, 4)
xv, yv = J.hoepfner.clip(*lim), J.hillenmeyer.clip(*lim)
cmap = LinearSegmentedColormap.from_list("grey", [light(INK2, 0.12), INK])
hb = axe.hexbin(xv, yv, gridsize=26, extent=(*lim, *lim), bins="log", cmap=cmap, mincnt=1, lw=0.1, edgecolors=SURF)
axe.axhline(0, color=MUTED, lw=0.5, zorder=0)
axe.axvline(0, color=MUTED, lw=0.5, zorder=0)
axe.set_xlim(*lim)
axe.set_ylim(*lim)
axe.set_aspect("equal")
axe.set_xlabel("Gene value, Hoepfner 2014 (z)")
axe.set_ylabel("Gene value, Hillenmeyer 2008 (z)")
p_txt = f"{rho_e.pvalue:.1e}".replace("e-", "×10$^{−") + "}$"
axe.text(0.03, 0.97, f"ρ = +{rho_e.correlation:.2f}\nP = {p_txt}\nn = {len(J):,} genes", transform=axe.transAxes,
         fontsize=5.0, va="top", ha="left", linespacing=1.2, bbox=dict(fc=SURF, ec="none", alpha=0.85, pad=1.0))
cax = axe.inset_axes([1.04, 0.05, 0.035, 0.4])
cb = fig.colorbar(hb, cax=cax)
cb.outline.set_visible(False)
cb.ax.tick_params(length=1.5, labelsize=5, width=0.4)
cb.ax.set_title("Genes", fontsize=5.0, loc="left", pad=2)

# ---------- F yeast-human agreement and yeast h ----------
axf1 = axes_mm(fig, 119, R3 + 2, 34, 14)
axf2 = axes_mm(fig, 119, R3 + 33, 52, 9)
rows = [("P3 Hoepfner-UKB", "Hoepfner – UKB", AQUA, "o"), ("P3 Hillenmeyer-UKB", "Hillenmeyer – UKB", VIOLET, "s")]
ax = axf1
ax.axvline(0, color=MUTED, lw=0.5, zorder=1)
for i, (k, lab, c, mk) in enumerate(rows):
    r, n, p = CONSISTENCY.loc[k, "stat"], int(CONSISTENCY.loc[k, "n"]), CONSISTENCY.loc[k, "p"]
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    ax.plot(np.tanh([z - 1.96 * se, z + 1.96 * se]), [i, i], color=c, lw=1.0, solid_capstyle="round", zorder=2)
    ax.plot([r], [i], mk, ms=3.6, color=c, mec=SURF, mew=0.4, zorder=3)
    ax.text(0.37, i, minus(f"{r:+.2f} (P = {p:.2f})"), fontsize=5.0, va="center", ha="left", color=INK2)
ax.set_yticks(range(len(rows)), [f"{lab} ({int(CONSISTENCY.loc[k, 'n'])})" for k, lab, _, _ in rows], fontsize=5.5)
ax.tick_params(axis="y", length=0, pad=3)
ax.invert_yaxis()
ax.set_ylim(len(rows) - 0.4, -0.6)
ax.set_xlim(-0.35, 0.35)
ax.set_xticks([-0.3, 0, 0.3])
ax.set_xlabel("Spearman ρ, yeast gene value vs human\nUKB carrier association (1:1 orthologs)")

ax = axf2
ax.set_xlim(0, 0.5)
ax.set_ylim(-0.6, 1.0)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.axvspan(min(h_splits), max(h_splits), color=light(AQUA, 0.25), lw=0, zorder=1)
ax.plot(h_splits, np.zeros(len(h_splits)), "o", ms=2.4, color=AQUA, mec=SURF, mew=0.3, zorder=3)
ax.axvline(0.5, color=INK2, lw=0.6, ls=(0, (2, 2)), zorder=1)
ax.text(max(h_splits) + 0.015, 0, minus(f"{round2(min(h_splits))}–{round2(max(h_splits))}"), fontsize=5.0, ha="left", va="center")
ax.text(0.488, 0.35, "Additive", fontsize=5.0, ha="right", va="bottom", color=INK2)
ax.text(0.008, 0.35, "Recessive", fontsize=5.0, ha="left", va="bottom", color=INK2)
ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
ax.set_xlabel("Yeast h (Hoepfner, held-out batches)")

panel_letters(fig, [[(axa, "a"), (axb1, "b")], [(axc, "c"), (axd, "d")], [(axe, "e"), (axf1, "f")]])
write_source_data(source, "figS5")
save(fig, "figS5")
