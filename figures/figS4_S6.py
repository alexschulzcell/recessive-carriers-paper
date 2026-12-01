"""Figures S4 and S6, both with carrier numbers counted from the rare variants of the burden tests.

Figure S4. Power. A Status of the gene-trait pairs with an expected direction; B pairs without a significant association
in which an effect of 0.043 SD (the median carrier effect on height) would be detectable with 80% power, against cohort
size (07_effect_size/carrier_atlas.tsv).
Figure S6. Population level. A per trait: genes with a carrier association (FDR < 0.05) and the fraction of participants
carrying a pLoF variant in one of these genes; B their share of the lower and upper tail; C pLoF carriers in all
recessive genes of the organ (10_skeletal_example/population_impact.tsv).
Source data: figures/source_data/figS4.tsv, figS6.tsv.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from style import (BLUE, GRID, INK, INK2, MM, MUTED, RED, RES, TRAIT_LABEL, W2, apply_style, axes_mm, panel_letters, save,
                   write_source_data)

apply_style()
ATLAS = pd.read_csv(RES / "07_effect_size/carrier_atlas.tsv", sep="\t")

# ---------------- Figure S4 ----------------
fig = plt.figure(figsize=(W2, 70 * MM))
axa = axes_mm(fig, 36, 6, 40, 52)
ax = axa
label = {"confirmed": "|z| > 3, expected direction", "opposite": "|z| > 3, opposite direction",
         "silent_measurable": "No association, MDE ≤ 0.2 SD", "not_yet_measurable": "No association, MDE > 0.2 SD",
         "excluded_clonal_haematopoiesis": "Excluded (TET2)"}
order = ["confirmed", "opposite", "silent_measurable", "not_yet_measurable", "excluded_clonal_haematopoiesis"]
n = ATLAS.status.value_counts()
y = np.arange(len(order))
ax.barh(y, [n.get(k, 0) for k in order], color=[BLUE, RED, MUTED, GRID, GRID], height=0.6)
for yy, k in zip(y, order):
    ax.text(n.get(k, 0) + 60, yy, f"{n.get(k, 0):,}", va="center", ha="left")
ax.set_yticks(y, [label[k] for k in order])
ax.invert_yaxis()
ax.set_xlim(0, 4600)
ax.set_xticks([0, 2000, 4000], ["0", "2,000", "4,000"])
ax.set_xlabel("Gene–trait pairs with an\nexpected direction (pLoF)")
OPEN = ATLAS.status.isin(["not_yet_measurable", "silent_measurable"])
axb = axes_mm(fig, 118, 6, 52, 52)
ax = axb
cs = np.sort(ATLAS.loc[OPEN, "cohort_size_needed"].dropna().values)
xs = np.logspace(5, 8, 200)
ax.plot(xs, [np.searchsorted(cs, x, side="right") for x in xs], color=BLUE, lw=1.2)
source = [dict(panel="A", status=k, n_pairs=int(n.get(k, 0))) for k in order]
for N, t, dy in [(5e5, "0.5 M", -350), (1.4e6, "1.4 M", 450), (5e6, "5 M", 450)]:
    k = int((cs <= N).sum())
    ax.scatter([N], [k], s=12, color=INK, zorder=3)
    ax.text(N / 1.25, k + dy, f"{t}: {k:,}", va="center", ha="right")
    source.append(dict(panel="B", cohort_size=N, pairs_testable=k))
ax.set_xscale("log")
ax.set_xlim(1e5, 1e8)
ax.set_yticks([0, 2000, 4000, 6000], ["0", "2,000", "4,000", "6,000"])
ax.set_xlabel("Exome cohort size")
ax.set_ylabel("Pairs testable with 80% power\n(effect 0.043 SD)")
panel_letters(fig, [[(axa, "a"), (axb, "b")]])
write_source_data(source, "figS4")
save(fig, "figS4")

# ---------------- Figure S6 ----------------
P = pd.read_csv(RES / "10_skeletal_example/population_impact.tsv", sep="\t")
P = P[P.analysis == "FDR<0.05"].reset_index(drop=True)
fig = plt.figure(figsize=(W2, 78 * MM))
y = np.arange(len(P))
ax1 = axes_mm(fig, 26, 8, 40, 58)
ax1.barh(y, P.carrier_fraction * 100, color=BLUE, height=0.6)
ax1.set_yticks(y, [f"{TRAIT_LABEL.get(t, t)} ({g})" for t, g in zip(P.trait, P.n_genes)])
ax1.invert_yaxis()
ax1.set_xlabel("Participants carrying a pLoF\nvariant in these genes (%)")
for yy, v in zip(y, P.carrier_fraction * 100):
    ax1.text(v + 0.03, yy, f"{v:.2f}", va="center", ha="left")
ax1.set_xlim(0, 2.0)
ax2 = axes_mm(fig, 92, 8, 40, 58, sharey=ax1)
ax2.barh(y - 0.17, P.AF_lower * 100, color=INK2, height=0.32, label="Below −2 SD")
ax2.barh(y + 0.17, P.AF_upper * 100, color=MUTED, height=0.32, label="Above +2 SD")
plt.setp(ax2.get_yticklabels(), visible=False)
ax2.set_xlabel("Share of the tail attributable\nto these carriers (%)")
ax2.set_xlim(0, 0.5)
ax2.legend(loc="lower right")
ax3 = axes_mm(fig, 145, 8, 25, 58, sharey=ax1)
ax3.barh(y, P.carriers_all_AR_genes * 100, color=GRID, height=0.6)
for yy, v in zip(y, P.carriers_all_AR_genes * 100):
    ax3.text(v + 0.5, yy, f"{v:.1f}", va="center", ha="left")
plt.setp(ax3.get_yticklabels(), visible=False)
ax3.set_xlim(0, 32)
ax3.set_xlabel("pLoF carriers, all\nrecessive genes of\nthe organ (%)")
panel_letters(fig, [[(ax1, "a"), (ax2, "b"), (ax3, "c")]])
write_source_data(P.to_dict("records"), "figS6")
save(fig, "figS6")
