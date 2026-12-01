"""Figure S2. The dominance coefficient h in detail.

A  Scale error and correction: patient SDS before and after recalculation (capped at |8|) for each gene-trait pair.
B  h for each pair: height (main test) against the other traits.
C  Median h with interquartile range: main test and sensitivity analyses.
D  Heterozygotes measured in the literature, and the pre-specified secondary hypotheses H2 and H3.
Inputs: 07_effect_size/dominance_coefficient_height.tsv, dominance_coefficient_height_tests.tsv,
dominance_coefficient_literature_heterozygotes.tsv. Source data: figures/source_data/figS2.tsv.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from style import (GRID, INK, INK2, MM, MUTED, NULLBAND, ORANGE, RES, SURF, TRAIT_LABEL, W2, apply_style, panel_letters, save,
                   schema_axes, signed, write_source_data)

T = pd.read_csv(RES / "07_effect_size/dominance_coefficient_height.tsv", sep="\t")
H = T[T.h.notna()].copy()
TESTS = pd.read_csv(RES / "07_effect_size/dominance_coefficient_height_tests.tsv", sep="\t")
LIT = pd.read_csv(RES / "07_effect_size/dominance_coefficient_literature_heterozygotes.tsv", sep="\t")
source = []


def h1(name):
    return TESTS[(TESTS.test == "H1") & (TESTS.analysis == name)].iloc[0]


S = [("Height, main test (UKB)", h1("MAIN TEST: height only"), True),
     ("Height, without capped values", h1("height, without clipped rows"), False),
     ("Height, ≥ 8 patients per study", h1("height, n >= 8 patients"), False),
     ("All traits", h1("all traits (as `07_effect_size/03_dominance_coefficient.py`)"), False),
     ("All traits except height", h1("all except height"), False),
     ("All traits, without capped values", h1("without clipped rows (|SDS| = 8)"), False),
     ("All traits, ≥ 8 patients per study", h1("studies with n >= 8 patients only"), False),
     ("AstraZeneca carrier effects only", h1("AZ carrier effects only (not calibrated)"), False)]
assert int(S[0][1].n) == (H.trait == "height").sum()
H2 = TESTS[(TESTS.test == "H2") & (TESTS.analysis == "main-product genes vs others, all")].iloc[0]
H3 = TESTS[(TESTS.test == "H3") & (TESTS.analysis == "h against s_het, all")].iloc[0]
source += [dict(panel="A", symbol=r.symbol, trait=r.trait, sds_before_correction=r.sds_before_correction, sds_patients=r.sds_patients,
                sds_source=r.sds_source) for r in T.itertuples()]
source += [dict(panel="B", symbol=r.symbol, trait=r.trait, h=r.h) for r in H.itertuples()]
source += [dict(panel="C", analysis=lab, n=int(v.n), median_h=v.median_h, q1=v.q1, q3=v.q3) for lab, v, _ in S]
source += [dict(panel="D", symbol=r.symbol, trait=r.trait, n=r.het_n, h_literature=r.h_lit, h_ukb=r.h_ours) for r in LIT.itertuples()]
source += [dict(panel="D", analysis="H2", median_h=H2.median_h, median_h_other=H2.median_h_other, p=H2.p),
           dict(panel="D", analysis="H3", rho=H3.rho, p=H3.p, n=int(H3.n))]

apply_style()
fig = plt.figure(figsize=(W2 - 2 * MM, 150 * MM))
G0 = fig.add_gridspec(2, 1, height_ratios=[1, 1.0], hspace=0.42, left=0.0, right=0.975, top=0.96, bottom=0.07)
g1 = G0[0].subgridspec(1, 5, width_ratios=[9, 62, 36, 14, 44], wspace=0)
g2 = G0[1].subgridspec(1, 4, width_ratios=[46, 44, 24, 56], wspace=0)

# ---------- A ----------
axa = fig.add_subplot(g1[1])
ax = axa
SOURCES = [("SDS reported by the study", "SDS reported by the study", "o", INK, True),
           ("recalculated, log-normal", "Recalculated, log-normal", "s", ORANGE, False),
           ("recalculated, linear", "Recalculated, linear", "^", MUTED, True)]
ax.axhspan(-8, 8, color=NULLBAND, lw=0, zorder=0)
ax.plot([-12, 12], [-12, 12], color=MUTED, lw=0.5, ls=(0, (2, 2)), zorder=1)
for key, lab, mk, c, fill in SOURCES:
    x = T[T.sds_source == key]
    ax.scatter(x.sds_before_correction, x.sds_patients, s=10, marker=mk, color=c if fill else SURF, edgecolor=c, lw=0.6, zorder=3, label=lab)
for sym, trait, dx, dy in [("SLC25A13", "ggt", -2, -2.6), ("FAN1", "creat", -2, -5.0)]:
    r = T[(T.symbol == sym) & (T.trait == trait)].iloc[0]
    ax.annotate(f"{sym} ({trait.upper()})", (r.sds_before_correction, r.sds_patients),
                xytext=(r.sds_before_correction + dx, r.sds_patients + dy), fontsize=5, style="italic", ha="right" if dx < 0 else "left",
                va="top", color=INK2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.3, shrinkA=0.5, shrinkB=1.5))
ax.set_xlim(-13, 58)
ax.set_ylim(-10, 10)
ax.set_xlabel("Patient value (SDS) before correction")
ax.set_ylabel("Patient value (SDS), corrected")
ax.legend(loc="upper left", bbox_to_anchor=(1.03, 1.0), ncol=1, fontsize=5, borderaxespad=0.2, handletextpad=0.2, frameon=False)

# ---------- B ----------
axb = fig.add_subplot(g1[4])
ax = axb
rng = np.random.default_rng(1)  # jitter of the display only
for i, (lab, sel, c) in enumerate([("Height\n(main test)", H.trait == "height", INK), ("Other traits", H.trait != "height", MUTED)]):
    v = H[sel].h.values
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=7, color=c, lw=0, alpha=0.8, zorder=3)
    md = np.median(v)
    ax.plot([i - 0.3, i + 0.3], [md, md], color=c, lw=1.2, zorder=4)
    ax.text(i + 0.33, md, f"{md:.4f}", fontsize=5, va="center", ha="left", color=c)
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
ax.axhline(0.5, color=MUTED, lw=0.5, ls=(0, (1, 1.2)), zorder=1)
ax.text(1.65, 0.5, "additive", fontsize=5, va="bottom", ha="right", color=MUTED)
ax.set_yscale("symlog", linthresh=0.02)
ax.set_ylim(-0.2, 0.7)
ax.set_yticks([-0.1, 0, 0.01, 0.1, 0.5], ["−0.1", "0", "0.01", "0.1", "0.5"])
ax.minorticks_off()
ax.set_xticks([0, 1], [f"Height\n({(H.trait == 'height').sum()} genes)", f"Other traits\n({(H.trait != 'height').sum()} pairs)"])
ax.set_xlim(-0.6, 1.7)
ax.tick_params(axis="x", length=0)
ax.set_ylabel("Dominance coefficient h (lower bound)")

# ---------- C ----------
axc = fig.add_subplot(g2[1])
ax = axc
for i, (lab, v, main) in enumerate(S):
    c = INK if main else INK2
    ax.plot([v.q1, v.q3], [i, i], color=GRID if not main else MUTED, lw=2.2, solid_capstyle="butt", zorder=1)
    ax.scatter(v.median_h, i, s=14 if main else 9, color=c, zorder=3, lw=0)
    ax.text(1.03, i, f"{v.median_h:.4f} (n = {int(v.n)})", fontsize=5, va="center", ha="left", color=c, transform=ax.get_yaxis_transform())
ax.axvline(0, color=MUTED, lw=0.5, zorder=0)
ax.set_yticks(range(len(S)), [s[0] for s in S])
ax.set_ylim(len(S) - 0.5, -0.6)
ax.set_xlim(-0.012, 0.07)
ax.set_xticks([0, 0.02, 0.04, 0.06])
ax.set_xlabel("Median h (bar, interquartile range)")

# ---------- D ----------
axd = schema_axes(fig.add_subplot(g2[3]))
axd.text(0.0, 0.98, "Heterozygotes measured in the literature", fontsize=5.5, fontweight="bold", va="top")
header = [("Gene", 0.0, "left"), ("Trait", 0.25, "left"), ("n", 0.62, "right"), ("h, lit.", 0.82, "right"), ("h, UKB", 1.0, "right")]
for t, x, ha in header:
    axd.text(x, 0.86, t, fontsize=5.2, va="top", ha=ha, color=INK2)
for i, r in enumerate(LIT.itertuples()):
    y = 0.77 - i * 0.085
    for val, (_, x, ha) in zip([r.symbol, TRAIT_LABEL[r.trait], f"{int(r.het_n)}", signed(r.h_lit, 3), signed(r.h_ours, 3)], header):
        axd.text(x, y, val, fontsize=5.2, va="top", ha=ha, style="italic" if x == 0 else "normal")
axd.text(0.0, 0.36, "Pre-specified secondary hypotheses", fontsize=5.5, fontweight="bold", va="top")
axd.text(0.0, 0.26, f"H2, main-product genes vs others:\nh {H2.median_h:.4f} vs {H2.median_h_other:.4f}, P = {H2.p:.2f}",
         fontsize=5.2, va="top", linespacing=1.3)
axd.text(0.0, 0.08, f"H3, h vs $s_{{het}}$: ρ = {signed(H3.rho, 2)}, P = {H3.p:.2f} (n = {int(H3.n)})", fontsize=5.2, va="top")

panel_letters(fig, [[(axa, "a"), (axb, "b")], [(axc, "c"), (axd, "d")]])
write_source_data(source, "figS2")
save(fig, "figS2")
