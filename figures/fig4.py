"""Figure 4. Associations become stronger with predicted variant deleteriousness, and the carrier effect is about 1% of
the patient effect for height.

A  Variant classes ordered by predicted loss of function (schematic).
B  Mean association in the expected direction (d) by AlphaMissense class and for pLoF variants, UK Biobank single-variant
   data and the replication cohorts (06_variant_damage/alphamissense_uk_biobank.tsv and
   alphamissense_replication_cohorts.tsv, rows "class mean"); bracket: pathogenic minus benign within pairs (T17-2).
C  Within-pair slope of d on the AlphaMissense score against two null models (T17-1 and T17-3 rows).
D  Height, sitting height and heel BMD: binned association against AlphaMissense score for genes of short- and
   tall-stature disorders, with the within-pair slopes (variant table in RC_RESULTS_DIR/cache/alphamissense;
   slopes in alphamissense_uk_biobank_slopes.tsv).
E  Pre-specified test of gene specificity (T17-4): observed slope against the 500 permutations of the workflow
   (alphamissense_uk_biobank_t17_4_null.tsv), and per trait the slope difference between genes of increasing and
   decreasing disorders.
F  Dominance coefficient h for height, UK Biobank (07_effect_size/dominance_coefficient_height.tsv).
Source data: figures/source_data/fig4.tsv.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from rcarriers import alphamissense_dose as amd
from style import (BLUE, GRID, INK, INK2, MM, MUTED, RED, RES, SURF, TRAIT_LABEL, VIOLET, W2, apply_style, axes_mm,
                   p_text, panel_letters, save, signed, write_source_data)

apply_style()
DOWN, UP = (INK, "v"), (VIOLET, "^")       # genes whose disease lowers / raises the trait
AM_COLOR = {"benign": "#f6c3a6", "ambiguous": "#f0935f", "pathogen": "#c4461a"}   # light to dark orange
source = []


def read(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


# ---------------- values from the workflow results ----------------
UKB = read("06_variant_damage/alphamissense_uk_biobank.tsv").set_index("test")
REP = read("06_variant_damage/alphamissense_replication_cohorts.tsv").set_index("test")
SLOPES = read("06_variant_damage/alphamissense_uk_biobank_slopes.tsv")
NULL4 = read("06_variant_damage/alphamissense_uk_biobank_t17_4_null.tsv").permuted_slope.values
SL = {(r.trait, int(r.expected_sign)): (r.slope, int(r.n)) for r in SLOPES.itertuples()}
CLASSES = ["benign", "ambiguous", "pathogen", "plof"]
CLASS_UKB = [(k, UKB.loc[f"class mean {k}", "beta"], UKB.loc[f"class mean {k}", "se"], UKB.loc[f"class mean {k}", "n"]) for k in CLASSES]
CLASS_REP = [(k, REP.loc[f"class mean {k}", "beta"], REP.loc[f"class mean {k}", "se"], REP.loc[f"class mean {k}", "n"]) for k in CLASSES]
T1, T2, T3, T4 = (UKB.loc[t] for t in ("T17-1 pooled", "T17-2 pathogen-benign", "T17-3 direction maps of other genes", "T17-4 bidirectional"))

# variant table of the UK Biobank analysis (written by 06_variant_damage/02_alphamissense_uk_biobank.py)
X = pd.read_csv(RES / "cache" / "alphamissense" / "alphamissense_variants_backman.tsv.gz", sep="\t", dtype={"ch": str})
X, MS = amd.orient(X)
MS = MS[MS.groupby("cell").am.transform("size") >= 2]

U = read("07_effect_size/dominance_coefficient_height.tsv")
U = U[U.trait == "height"].copy()

for k, m, se, n in CLASS_UKB:
    source.append(dict(panel="B", data="UKB single variants", variant_class=k, mean_d=m, se=se, n_variants=n))
for k, m, se, n in CLASS_REP:
    source.append(dict(panel="B", data="G&H, FMS, exome chip", variant_class=k, mean_d=m, se=se, n_variants=n))
source.append(dict(panel="B", data="UKB", variant_class="pathogenic - benign within pairs", mean_d=T2.beta, p=T2.p))
source += [dict(panel="C", data="UKB", variant_class=lab, mean_d=b, perm_mean=pm, perm_sd=ps)
           for lab, b, pm, ps in (("observed slope", T1.beta, np.nan, np.nan),
                                  ("null: scores permuted within pairs", np.nan, T1.perm_mean, T1.perm_sd),
                                  ("null: direction maps of other genes", np.nan, T3.perm_mean, T3.perm_sd))]
source += [dict(panel="E", data="UKB", variant_class=f"{t}, expected {s:+d}", mean_d=b, n_variants=n) for (t, s), (b, n) in SL.items()]
source.append(dict(panel="E", data="UKB", variant_class="T17-4 observed", mean_d=T4.beta, z=T4.dz, p=T4.p))
source += [dict(panel="F", data="UKB", symbol=r.symbol, sds_patients=r.sds_patients, b_het=r.b_het, h=r.h) for r in U.itertuples()]

# ---------------- layout ----------------
fig = plt.figure(figsize=(W2, 222 * MM))
R1, R2, R3 = 10, 92, 166   # top edges of the three rows (mm)

# ---------- A schematic ----------
axa = axes_mm(fig, 1.5, R1 - 4, 67, 56)
axa.set_axis_off()
axa.set_xlim(0, 1)
axa.set_ylim(0, 1)
levels = [("Benign", "AM\n< 0.34", AM_COLOR["benign"]), ("Ambi-\nguous", "0.34–\n0.56", AM_COLOR["ambiguous"]),
          ("Patho-\ngenic", "AM\n> 0.56", AM_COLOR["pathogen"]), ("pLoF", "1 copy\nlost", BLUE), ("Bi-\nallelic", "patient", RED)]
bw, gap, y0 = 0.172, 0.0255, 0.50
for k, (t, s, c) in enumerate(levels):
    x0 = k * (bw + gap)
    axa.add_patch(FancyBboxPatch((x0, y0), bw, 0.17, boxstyle="round,pad=0,rounding_size=0.025", fc=c, ec="none"))
    axa.text(x0 + bw / 2, y0 + 0.085, t, ha="center", va="center", fontsize=5.2, linespacing=0.95,
             color=SURF if k >= 2 else INK, fontweight="bold" if k >= 3 else None)
    if s:
        axa.text(x0 + bw / 2, y0 - 0.035, s, ha="center", va="top", fontsize=5.0, color=INK2, linespacing=1.0)
    if k < 4:
        axa.add_patch(FancyArrowPatch((x0 + bw + 0.003, y0 + 0.085), (x0 + bw + gap - 0.003, y0 + 0.085),
                                      arrowstyle="-|>", mutation_scale=4, color=MUTED, lw=0.5))


def bracket(x0, x1, y, txt, above=True, c=INK2, fs=5.3):
    d = 0.035 if above else -0.035
    axa.plot([x0, x0, x1, x1], [y - d, y, y, y - d], color=c, lw=0.6)
    axa.text((x0 + x1) / 2, y + (0.025 if above else -0.03), txt, ha="center", va="bottom" if above else "top", fontsize=fs, color=c)


def x_level(k):
    return k * (bw + gap)


bracket(x_level(0) + 0.01, x_level(2) + bw - 0.01, 0.75, "Missense, AlphaMissense class")
bracket(x_level(0) + 0.01, x_level(3) + bw - 0.01, 0.93, "Heterozygous carrier: one copy affected (B–E)")
bracket(x_level(4) + 0.01, x_level(4) + bw - 0.01, 0.75, "0 copies (F)")
axa.add_patch(FancyArrowPatch((0.0, 0.17), (1.0, 0.17), arrowstyle="-|>", mutation_scale=6, color=INK2, lw=0.8))
axa.text(0.5, 0.12, "Increasing loss of gene function", ha="center", va="top", fontsize=5.5, color=INK)

# ---------- B class means ----------
axb = axes_mm(fig, 83, R1, 37, 45)
ax = axb
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
xs = np.arange(4)
for (res, off, fill) in [(CLASS_UKB, -0.13, True), (CLASS_REP, +0.13, False)]:
    mu = np.array([r[1] for r in res])
    ax.plot(xs + off, mu, color=INK2 if fill else MUTED, lw=0.6, zorder=2, ls="-" if fill else (0, (2, 1.2)))
    for i, (k, m_, s_, n_) in enumerate(res):
        c = BLUE if k == "plof" else AM_COLOR[k]
        mk = "o" if k == "plof" else "s"
        ax.errorbar(xs[i] + off, m_, yerr=1.96 * s_, fmt="none", ecolor=c if fill else MUTED, elinewidth=0.6, capsize=0, zorder=2)
        ax.scatter(xs[i] + off, m_, s=16 if fill else 13, marker=mk, color=c if fill else SURF, edgecolor=c,
                   lw=0.3 if fill else 0.8, zorder=3)
ax.set_xticks(xs, ["Benign", "Ambig.", "Pathog.", "pLoF"], fontsize=5.3)
for i, r in enumerate(CLASS_UKB):
    ax.text(xs[i], -0.13, f"({r[3] / 1000:.0f}k)", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.0, color=INK2)
ax.set_xlim(-0.5, 3.5)
ax.set_ylabel("Association in expected direction\n(mean signed z, d)")
ax.legend(handles=[Line2D([], [], marker="s", ls="-", color=INK2, mfc=AM_COLOR["pathogen"], mec=AM_COLOR["pathogen"], ms=3.2, lw=0.6,
                          label="UKB 450k"),
                   Line2D([], [], marker="s", ls=(0, (2, 1.2)), color=MUTED, mfc=SURF, mec=AM_COLOR["pathogen"], ms=3.2, lw=0.6, mew=0.8,
                          label="G&H, FMS, exome chip")],
          loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=2, fontsize=5, borderaxespad=0.2, columnspacing=0.8, handlelength=1.6)
yk = 0.072   # bracket pathogenic - benign
ax.plot([0, 0, 2, 2], [yk - 0.004, yk, yk, yk - 0.004], color=INK2, lw=0.5)
ax.text(1, yk + 0.003, f"Pathogenic − benign\nwithin pair {signed(T2.beta, 3)}\n{p_text(T2.p)}", ha="center", va="bottom", fontsize=5.0,
        color=INK2)
# pLoF value above all error bars (the wide replication intervals leave no room beside it), leader line to the marker
_ytop = max(r[1] + 1.96 * r[2] for r in CLASS_REP + CLASS_UKB) + 0.004
ax.annotate(f"+{CLASS_UKB[3][1]:.3f}", (3 - 0.13, CLASS_UKB[3][1] + 1.96 * CLASS_UKB[3][2] + 0.002), xytext=(3 - 0.13, _ytop), ha="center",
            va="bottom", fontsize=5.0, color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.4, shrinkA=0.5, shrinkB=0.5))
ax.set_ylim(-0.03, _ytop + 0.014)
ax.text(-0.42, CLASS_UKB[0][1] - 1.96 * CLASS_UKB[0][2] - 0.003, f"+{CLASS_UKB[0][1]:.3f}", ha="left", va="top", fontsize=5.0, color=INK2)

# ---------- C slope against two null models ----------
axc = axes_mm(fig, 147, R1, 27, 45)
ax = axc
rows_c = [("Observed", T1.beta, None), ("Null: AM shuffled\nwithin gene × trait", T1.perm_mean, T1.perm_sd),
          ("Null: other genes'\ndirection maps", T3.perm_mean, T3.perm_sd)]
for i, (lab, m_, sd) in enumerate(rows_c):
    if sd is None:
        ax.scatter(m_, i, s=18, marker="o", color=INK, zorder=3)
        ax.text(m_ + 0.008, i - 0.1, f"+{m_:.3f}\nZ {signed(T1.dz)}", ha="left", va="center", fontsize=5.0, color=INK)
    else:
        ax.plot([m_ - 2 * sd, m_ + 2 * sd], [i, i], color=GRID, lw=2.4, solid_capstyle="butt", zorder=1)
        ax.plot([m_ - sd, m_ + sd], [i, i], color=MUTED, lw=2.4, solid_capstyle="butt", zorder=2)
        ax.scatter(m_, i, s=10, marker="o", color=SURF, edgecolor=INK2, lw=0.6, zorder=3)
        ax.text(m_, i - 0.17, f"{m_:+.3f} ± {sd:.3f}", ha="center", va="bottom", fontsize=5.0, color=INK2,
                bbox=dict(boxstyle="square,pad=0.15", fc=SURF, ec="none"), zorder=4)
ax.axvline(T1.beta, color=INK, lw=0.4, ls=(0, (2, 2)), zorder=0)
ax.axvline(0, color=MUTED, lw=0.5, zorder=0)
ax.set_yticks(range(3), [r[0] for r in rows_c], fontsize=5.2)
ax.set_ylim(2.5, -0.6)
ax.set_xlim(-0.03, 0.095)
ax.set_xticks([0, 0.03, 0.06, 0.09])
ax.set_xlabel("Within-pair slope of d on\nAlphaMissense,\nall traits")
ax.legend(handles=[Line2D([], [], color=MUTED, lw=2.4, label="±1 SD"), Line2D([], [], color=GRID, lw=2.4, label="±2 SD")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=5, borderaxespad=0.2, columnspacing=0.8)


# ---------- D height and two further skeletal traits ----------
def crossing(ax, trait, labels, nq=5, large=True):
    sub = MS[MS.trait == trait].copy()
    sub["zc"] = sub.zo - sub.groupby("cell").zo.transform("mean")
    ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
    out = {}
    for s, (c, mk), lab in [(-1, DOWN, labels[0]), (1, UP, labels[1])]:
        x = sub[sub.s == s]
        q = pd.qcut(x.am, nq, labels=False, duplicates="drop")
        g = x.groupby(q).agg(am=("am", "mean"), zc=("zc", "mean"), sd=("zc", "std"), n=("zc", "size"))
        ax.errorbar(g.am, g.zc, yerr=1.96 * g.sd / np.sqrt(g.n), fmt="none", ecolor=c, elinewidth=0.5, alpha=0.7, zorder=2)
        ax.scatter(g.am, g.zc, s=14 if large else 9, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
        b = SL[(trait, s)][0]
        xm = x.am.mean()
        xx = np.array([0.03, 0.99])
        ax.plot(xx, b * (xx - xm), color=c, lw=0.8, zorder=2)
        out[s] = (b, SL[(trait, s)][1], lab, c, xm)
        for r in g.itertuples():
            source.append(dict(panel="D", data="UKB", trait=trait, expected_direction=s, am_bin_mean=r.am, mean_centred_z=r.zc,
                               sd=r.sd, n_variants=r.n))
    ax.set_xlim(0, 1.02)
    ax.set_xticks([0, 0.5, 1])
    return out


axd = axes_mm(fig, 16, R2, 36, 50)
ax = axd
o = crossing(axd, "height", ("Short-stature genes", "Tall-stature genes"))
ax.set_ylim(-0.42, 0.42)
ax.set_xlabel("AlphaMissense pathogenicity")
ax.set_ylabel("Height association z\n(centered within gene)")
ax.text(0.985, -0.135, signed(o[-1][0], 3), color=INK, fontsize=5.2, ha="right", va="top")
ax.text(0.885, 0.25, f"+{o[1][0]:.3f}", color=VIOLET, fontsize=5.2, ha="right", va="center")
ax.legend(handles=[Line2D([], [], marker="v", color=INK, ms=3.5, lw=0.8, label=f"Short-stature genes ({o[-1][1]:,})"),
                   Line2D([], [], marker="^", color=VIOLET, ms=3.5, lw=0.8, label=f"Tall-stature genes ({o[1][1]:,})")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=1, fontsize=5, borderaxespad=0.2, handlelength=1.6)
small = []
for r, (trait, lab, arrows) in enumerate([("sitheight", "Sitting height z", ("↓", "↑")), ("ebmd", "Heel BMD z", ("↓", "↑"))]):
    ax = axes_mm(fig, 67, R2 + 3 + r * 31, 26, 17)
    small.append(ax)
    o = crossing(ax, trait, arrows, nq=4, large=False)
    ax.set_ylim(-0.42, 0.42) if trait == "sitheight" else ax.set_ylim(-0.25, 0.25)
    ax.set_ylabel(lab, fontsize=5.5)
    if r == 1:
        ax.set_xlabel("AlphaMissense")
    else:
        ax.set_xticklabels([])
    # slopes (n) above the axis, one below the other, so that they do not cover data
    ax.text(0.0, 1.20, f"▲ {signed(o[1][0], 3)} ({o[1][1]:,})", transform=ax.transAxes, color=VIOLET, fontsize=5.0, va="bottom", ha="left")
    ax.text(0.0, 1.03, f"▼ {signed(o[-1][0], 3)} ({o[-1][1]:,})", transform=ax.transAxes, color=INK, fontsize=5.0, va="bottom", ha="left")

# ---------- E T17-4 ----------
axe = axes_mm(fig, 105, R2, 21, 50)
ax = axe
ax.hist(NULL4, bins=24, color=GRID, edgecolor=MUTED, lw=0.3)
ax.axvline(T4.beta, color=INK, lw=1.0)
ax.text(T4.beta + 0.0044, ax.get_ylim()[1] * 0.98, f"Observed\n+{T4.beta:.3f}\nZ {signed(T4.dz)}\n{p_text(T4.p)}", ha="left", va="top", fontsize=5.0)
ax.set_xlabel("Within-pair slope,\n11 traits with genes\nof both directions")
ax.set_ylabel("Permutations")
ax.set_xlim(0.01, 0.112)
ax.set_xticks([0.02, 0.05, 0.08], ["0.02", "0.05", "0.08"])

axe2 = axes_mm(fig, 159.5, R2, 15, 50)
ax = axe2
traits = sorted({t for t, _ in SL}, key=lambda t: SL[(t, 1)][0] - SL[(t, -1)][0])
diff = [SL[(t, 1)][0] - SL[(t, -1)][0] for t in traits]
n_min = [min(SL[(t, 1)][1], SL[(t, -1)][1]) for t in traits]
y = np.arange(len(traits))
ax.axvline(0, color=MUTED, lw=0.5)
for yi, d_, t in zip(y, diff, traits):
    c = INK if d_ > 0 else MUTED
    ax.plot([0, d_], [yi, yi], color=c, lw=0.7)
    ax.scatter(d_, yi, s=10, color=c, zorder=3)
ax.set_yticks(y, [f"{TRAIT_LABEL[t]} ({n:,})" for t, n in zip(traits, n_min)], fontsize=5.0)
n_positive = sum(d_ > 0 for d_ in diff)
ax.set_xlabel(f"Slope ↑-genes\n− ↓-genes ({n_positive} of\n{len(traits)} traits > 0)")
ax.set_xlim(-0.35, 0.6)
ax.set_xticks([0, 0.5], ["0", "0.5"])


# ---------- F h ----------
def h_panel(ax, df, bcol, c, mk, fill, txt, ylim, names):
    xx = np.array([-9, 5])
    ax.set_xlim(-8.8, 4.3)
    ax.set_ylim(*ylim)
    box = dict(boxstyle="square,pad=0.15", fc=SURF, ec="none")
    for hv, ls in [(0.01, "-"), (0.1, (0, (3, 1.5))), (0.5, (0, (1, 1.2)))]:
        ax.plot(xx, hv * xx, color=MUTED, lw=0.5, ls=ls, zorder=1)
        yl = hv * -8.6
        if hv == 0.01:
            ax.text(4.2, hv * 4.2 - 0.02 * (ylim[1] - ylim[0]), "h = 0.01", fontsize=5.0, color=MUTED, va="top", ha="right", bbox=box, zorder=4)
        elif yl > ylim[0]:
            ax.text(-8.6, yl - 0.012 * (ylim[1] - ylim[0]), f"h = {hv:g}", fontsize=5.0, color=MUTED, va="top", ha="left", bbox=box, zorder=4)
        else:
            yb = ylim[0] + 0.01 * (ylim[1] - ylim[0])
            ax.text(yb / hv + 0.15, yb, f"{hv:g}", fontsize=5.0, color=MUTED, va="bottom", ha="left", bbox=box, zorder=4)
    ax.axhline(0, color=GRID, lw=0.5, zorder=0)
    ax.axvline(0, color=GRID, lw=0.5, zorder=0)
    ax.scatter(df.sds_patients, df[bcol], s=11, marker=mk, color=c if fill else SURF, edgecolor=c, lw=0.3 if fill else 0.7, zorder=3)
    ax.set_xlabel("Patient height (SDS, 0 copies)")
    ax.text(0.03, 0.97, txt, transform=ax.transAxes, fontsize=5.5, va="top", ha="left", color=INK2, linespacing=1.3)
    for s_ in names:
        r = df[df.symbol == s_]
        if len(r):
            dy = 0.06 if s_ == "POR" else 0.0   # lift POR above the h = 0.1 line
            left = s_ in ("NPR3", "KDELR2")
            ax.text(r.sds_patients.values[0] + (-0.3 if left else 0.3), r[bcol].values[0] + dy, s_, fontsize=5.0, style="italic",
                    ha="right" if left else "left", va="bottom" if dy else "center", color=INK2)


axf1 = axes_mm(fig, 18, R3, 88, 42)
h_panel(axf1, U, "b_het", INK, "o", True, f"UK Biobank ({len(U)} genes)", (-0.38, 0.62), ["NPR3", "KDELR2", "POR"])
axf1.set_ylabel("Carrier effect, one pLoF\ncopy (β, SD)")

axf3 = axes_mm(fig, 134, R3, 34, 42)
ax = axf3
h = U.h.values
q1, md, q3 = np.percentile(h, [25, 50, 75])
jitter = (np.random.default_rng(0).random(len(h)) - 0.5) * 0.28   # horizontal jitter of the display only
ax.scatter(jitter, h, s=4, marker="o", color=INK, edgecolor=INK, lw=0.25, alpha=0.6, zorder=2)
ax.plot([-0.22, 0.22], [md, md], color=INK, lw=1.4, zorder=3)
ax.plot([0, 0], [q1, q3], color=INK, lw=0.8, zorder=3)
ax.text(0.26, md, f"{md:.4f}", fontsize=5.0, va="center", ha="left", color=INK)
ax.axhline(0, color=MUTED, lw=0.5)
ax.axhline(0.5, color=MUTED, lw=0.5, ls=(0, (1, 1.2)))
ax.set_yscale("symlog", linthresh=0.02, linscale=1.2)
ax.set_ylim(-0.11, 0.7)
ax.set_yticks([-0.05, 0, 0.01, 0.02, 0.1, 0.5], ["−0.05", "0", "0.01", "0.02", "0.1", "0.5"])
ax.set_xticks([0], [f"UKB\n({len(U)} genes)"])
ax.set_xlim(-0.6, 1.0)
ax.set_ylabel("Dominance h, height\n(lower bound)")
ax.text(0.98, 0.5, "additive", fontsize=5.0, color=MUTED, ha="right", va="bottom")

panel_letters(fig, [[(axa, "a"), (axb, "b"), (axc, "c")], [(axd, "d"), (axe, "e")], [(axf1, "f")]])
write_source_data(source, "fig4")
save(fig, "fig4")
