"""Figure S1. Organ-level direction test and the general direction of gene loss.

A  Pre-specified organ-level direction tests T10-1 to T10-3, sensitivity analyses T10-5, leaving out one organ, and the
   organ-trait pairs with both directions (T10-6) (04_direction_test/direction_by_organ_tests.tsv).
B  Mean association in the expected direction for each unambiguous organ-trait pair, pLoF (direction_by_organ.tsv).
C  Fraction of associations in the expected direction by |z| stratum against the permutation null, post hoc
   (direction_by_organ_post_hoc.tsv).
Source data: figures/source_data/figS1.tsv.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from style import (BLUE, GRID, INK2, MM, MUTED, ORGAN_LABEL, RES, SURF, TRAIT_LABEL, VARIANT_CLASS, W2, apply_style, axes_mm,
                   null_band, panel_letters, save, schema_axes, write_source_data)

TESTS = pd.read_csv(RES / "04_direction_test/direction_by_organ_tests.tsv", sep="\t")
PAIRS = pd.read_csv(RES / "04_direction_test/direction_by_organ.tsv", sep="\t")
STRATA = pd.read_csv(RES / "04_direction_test/direction_by_organ_post_hoc.tsv", sep="\t")
source = []


def test(name, mask):
    x = TESTS[(TESTS.analysis == name) & (TESTS.set == mask)]
    return x.iloc[-1].to_dict() if len(x) else None


rows = [("Pre-specified tests (22 pairs)", None, None),
        (None, "All pairs", {"plof": test("T10-1 pLoF", "plof"), "mislc": test("T10-2 missense", "mislc"), "syn": test("T10-3 synonymous", "syn")}),
        ("Hardening (T10-5)", None, None)]
for name, label in [("locus-adjusted", "Locus-adjusted"), ("without top 10 genes", "Without top 10 genes"),
                    ("without top 25 genes", "Without top 25 genes"), ("fixed primary trait", "Fixed primary trait"),
                    ("primary trait + locus-adjusted", "Primary trait + locus")]:
    rows.append((None, label, {m: test(name, m) for m in ("plof", "mislc")}))
rows.append(("Leave one organ out (pLoF)", None, None))
for o in ["blood", "immune", "liver", "lipids", "lung", "muscle", "nervous", "kidney", "skeletal"]:
    rows.append((None, f"Without {ORGAN_LABEL[o].lower()}", {"plof": test(f"without {o}", "plof")}))
rows.append(("Organ–trait pairs with both directions", None, None))
rows.append((None, "Mixed pairs, descriptive", {m: test(f"mixed [{m}]", m) for m in ("plof", "mislc", "syn")}))
for group, label, v in rows:
    if v:
        source += [dict(panel="A", analysis=label, mask=m, z=r["dz"], p=r["p"], n=r["n"]) for m, r in v.items()]

E = PAIRS[(PAIRS.set == "plof") & (PAIRS.kind == "unambiguous")].sort_values("d_mean").reset_index(drop=True)
n_positive = int((E.d_mean > 0).sum())
source += [dict(panel="B", organ=r.organ, trait=r.trait, n=r.n, mean_d=r.d_mean) for r in E.itertuples()]

STRATUM = [("all", "All"), ("|z| < 2 (no signal)", "|z| < 2"), ("|z| 2-3", "|z| 2–3"), ("|z| > 3 (clear signal)", "|z| > 3")]
C = {(r.set, r.stratum): r for r in STRATA.itertuples()}
source += [dict(panel="C", mask=m, stratum=s, fraction=C[(m, s)].fraction, perm_mean=C[(m, s)].perm, perm_sd=C[(m, s)].perm_sd,
                p=C[(m, s)].p_perm, n=C[(m, s)].n) for m in ("plof", "mislc", "syn") for s, _ in STRATUM]

apply_style()
fig = plt.figure(figsize=(W2, 118 * MM))
T0, HA = 9, 92

# ---------- A ----------
axal = schema_axes(axes_mm(fig, 0.5, T0, 50, HA))
axa = axes_mm(fig, 51, T0, 26, HA)
ax = axa
n = len(rows)
for a in (axal, axa):
    a.set_ylim(n - 0.5, -1.0)
null_band(ax)
for i, (group, label, v) in enumerate(rows):
    if group:
        axal.text(0.0, i, group, fontsize=5.6, fontweight="bold", va="center")
        if i > 0:
            axal.plot([0, 1], [i - 0.5, i - 0.5], color=GRID, lw=0.5)
            ax.axhline(i - 0.5, color=GRID, lw=0.5, zorder=0)
        continue
    axal.text(0.05, i, label, fontsize=5.3, va="center")
    if v.get("plof"):
        axal.text(0.99, i, f"P = {v['plof']['p']:.3f}", fontsize=5.0, va="center", ha="right", color=BLUE)
    masks = [m for m in ("plof", "mislc", "syn") if m in v]
    for j, m in enumerate(masks):
        c, mk, _ = VARIANT_CLASS[m]
        off = (j - (len(masks) - 1) / 2) * 0.24
        ax.scatter(v[m]["dz"], i + off, s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
ax.set_xlim(-3, 5)
ax.set_xticks([-2, 0, 2, 4])
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Organ-level direction test\n(permutation Z)")
axal.text(0.99, -0.75, "pLoF", fontsize=5.0, ha="right", va="center", color=INK2)
axal.legend(handles=[plt.Line2D([], [], ls="", marker=VARIANT_CLASS[m][1], color=VARIANT_CLASS[m][0], ms=3.3, label=VARIANT_CLASS[m][2])
                     for m in ("plof", "mislc", "syn")],
            loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, fontsize=5, borderaxespad=0.2, columnspacing=0.6, handletextpad=0.1)

# ---------- B ----------
axb = axes_mm(fig, 122, T0, 20, HA)
ax = axb
y = np.arange(len(E))
ax.axvline(0, color=MUTED, lw=0.5, zorder=1)
for yi, r in zip(y, E.itertuples()):
    c = BLUE if r.d_mean > 0 else MUTED
    ax.plot([0, r.d_mean], [yi, yi], color=c, lw=0.7)
    ax.scatter(r.d_mean, yi, s=9, color=c, zorder=3, lw=0)
ax.set_yticks(y, [f"{ORGAN_LABEL[r.organ]}: {TRAIT_LABEL[r.trait]} ({r.n})" for r in E.itertuples()], fontsize=5.0)
ax.set_ylim(-0.7, len(E) - 0.3)
ax.set_xlim(-0.35, 0.45)
ax.set_xticks([-0.2, 0, 0.2, 0.4], ["−0.2", "0", "0.2", "0.4"])
ax.set_xlabel(f"Mean association in expected\ndirection, pLoF ({n_positive} of {len(E)} > 0)")

# ---------- C ----------
axc = axes_mm(fig, 155, T0, 20, HA)
ax = axc
for j, m in enumerate(("plof", "mislc", "syn")):
    c, mk, _ = VARIANT_CLASS[m]
    for i, (s, _) in enumerate(STRATUM):
        v = C[(m, s)]
        yy = i + (j - 1) * 0.25
        ax.plot([v.perm - 1.96 * v.perm_sd, v.perm + 1.96 * v.perm_sd], [yy, yy], color=GRID, lw=2.2, solid_capstyle="butt", zorder=1)
        ax.plot([v.perm] * 2, [yy - 0.09, yy + 0.09], color=INK2, lw=0.6, zorder=2)
        ax.scatter(v.fraction, yy, s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3)
ax.axvline(0.5, color=MUTED, lw=0.5, ls=(0, (2, 2)), zorder=0)
ax.set_yticks(range(len(STRATUM)), [label for _, label in STRATUM])
ax.set_ylim(len(STRATUM) - 0.5, -0.6)
ax.set_xlim(0.3, 0.82)
ax.set_xticks([0.3, 0.5, 0.7])
ax.set_xlabel("Fraction in expected\ndirection (post hoc)")

panel_letters(fig, [[(axal, "a"), (axb, "b"), (axc, "c")]])
write_source_data(source, "figS1")
save(fig, "figS1")
