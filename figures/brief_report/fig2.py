"""Fig. 2: the pattern holds across recessive disease genes.
A  Organ systems on the body: circle area = excess z^2 in organ-matched pairs (model with gene and trait fixed effects),
   color = Wald P of the same model; small open circles = no or negative excess.
B  Direction: height and ten other traits with genes of both directions.
C  Single variants (UK Biobank, about 450,000 exomes) in the 11 traits with both directions, by AlphaMissense class;
   P = pre-specified test of the gene-specific increase.
D  Direction test in each cohort (pLoF); combined P = Fisher's method over FinnGen, BioBank Japan and Genes & Health
   (variant-level data for Genes & Health, P = 0.13 alone).
Inputs: results of 03_organ_matched_test, 04_direction_test, 05_replication, 06_variant_damage and the AlphaMissense
variant cache. Outputs: fig2.pdf/png, source_data/fig2D.tsv."""
import numpy as np, pandas as pd
from common import *
apply_style()
R2 = RES
read = lambda f: pd.read_csv(R2 / f, sep="\t")
IT = "$\\it{P}$ = "
HF = 155
fig = plt.figure(figsize=(W2, 155 * MM))

# ---------- A body ----------
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, PathPatch
from body import body, person
heading(fig, 1, 3, "A", "Strongest where the disease strikes")
O = read("03_organ_matched_test/enrichment_per_organ.tsv").query("mask == 'plof' and genes == 'all genes'").set_index("organ")
M = read("03_organ_matched_test/enrichment_models.tsv").iloc[0]; assert M["mask"] == "plof" and M.permutation == "free"
EN = {"lipids": "Lipid metabolism", "skeletal": "Skeleton", "liver": "Liver", "kidney": "Kidney", "immune": "Immune system", "blood": "Blood", "nervous": "Nervous system",
      "muscle": "Muscle", "circulatory": "Heart and vessels", "lung": "Lung", "glucose": "Glucose metabolism"}
NG = {k.split(" (")[0]: int(k.split("(")[1][:-1]) for k in read("03_organ_matched_test/organ_trait_matrix_plof.tsv").iloc[:, 0]}   # genes with pLoF data
P_COLORS = LinearSegmentedColormap.from_list("p", ["#ffffff", "#cdeee0", "#6fcfaa", "#1b9a6c", "#0b5f45", "#053528"]); LMAX = 5
p_color = lambda p: P_COLORS(min(-np.log10(p), LMAX) / LMAX)                        # color = Wald P (log), area = excess z^2
BH = 76; a = axes_mm(fig, 1, 12, 80, BH); a.set_xlim(0, 80); a.set_ylim(BH, 0); a.set_axis_off(); S_, CX, Y0 = .70, 42.5, 1.5; RF = 2.15
a.add_patch(PathPatch(body(CX, Y0, S_), fc="#e7e6e2", ec="none", zorder=1))
POS = {"nervous": (0, 5.2, 1), "lung": (5.2, 22.5, 1), "circulatory": (1.6, 27.5, 1), "immune": (5.3, 32.3, 1), "kidney": (6.0, 40, 1), "skeletal": (5.2, 68, 1),
       "muscle": (-12.2, 27, -1), "liver": (-4.1, 33.2, -1), "glucose": (-.2, 37.6, -1), "lipids": (-3.1, 45.6, -1), "blood": (-5.4, 62, -1)}       # body units
YL = {"nervous": 5, "lung": 13.2, "circulatory": 20.4, "immune": 27.6, "kidney": 35.5, "skeletal": 50.5, "muscle": 14.5, "liver": 22.5, "glucose": 30, "lipids": 37.5, "blood": 46.5}
for o, (x, y, q) in POS.items():
    r = O.loc[o]; x, y = CX + x * S_, Y0 + y * S_; sig = r.p_wald < .05; ra = max(RF * np.sqrt(max(r.delta, 0)), .62); xl = CX + q * 15.8
    a.plot([x, xl - q * .7], [y, YL[o]], color=MUTED, lw=.5, zorder=2); a.add_patch(Circle((x, y), ra, fc=p_color(r.p_wald) if r.delta > .1 else SURF, ec=INK if r.delta > .1 else MUTED, lw=.55, zorder=3))
    ha = "left" if q > 0 else "right"; a.text(xl, YL[o] - 1.45, f"{EN[o]} ({NG[o]:,})", fontsize=7, ha=ha, va="center"); a.text(xl, YL[o] + 1.65, IT + p_text(r.p_wald), fontsize=7, ha=ha, va="center", color=INK if sig else MUTED, fontweight=None)
fig.text(6 / (W2 / MM), 1 - 8.3 / HF, "All systems, 1,750 genes: " + IT + p_text(M.p_wald), fontsize=7.5, va="center"); assert M.n_genes == 1750
# legends: size left, color right of the legs
a.text(1, 57.5, "Association strength (Δ$\\it{z}$²)", fontsize=7, va="center", color=INK2)
for x, v in ((2.6, .2), (8.2, 1), (16.5, 3)): a.add_patch(Circle((x, 64.2), RF * np.sqrt(v), fc=SURF, ec=INK, lw=.55)); a.text(x, 70, f"{v:g}", fontsize=7, ha="center", va="center", color=INK2)
a.text(59, 61, "$\\it{P}$ value", fontsize=7, va="center", color=INK2); a.imshow(np.linspace(0, 1, 256)[None], extent=(59, 80, 67, 64), cmap=P_COLORS, aspect="auto", zorder=2); a.set_xlim(0, 80); a.set_ylim(BH, 0)
a.plot([59, 80, 80, 59, 59], [64, 64, 67, 67, 64], color=INK, lw=.5, zorder=3)
for p, t in ((1, "1"), (.05, "0.05"), (1e-3, "0.001"), (1e-5, "10$^{−5}$")): x = 59 + 21 * -np.log10(p) / LMAX; a.plot([x, x], [67, 67.8], color=INK, lw=.5); a.text(x, 70, t, fontsize=7, ha="center", va="center", color=INK2)

# ---------- B direction ----------
heading(fig, 86, 3, "B", "Same direction as the disease")
U0 = read("04_direction_test/direction_models.tsv").iloc[0]; assert U0["mask"] == "plof" and U0.traits == "all"
G = read("04_direction_test/direction_gene_values.tsv"); G = G[(G.trait == "height") & G.z_centred_plof.notna()]
K = read("04_direction_test/traits_with_both_directions.tsv").query("variant_class == 'pLoF'").set_index("trait")
b = axes_mm(fig, 96, 17, 28, 55); rng = np.random.default_rng(1); b.axhline(0, color=MUTED, lw=.6, zorder=1)
for x, s, c, l in ((0, 1, RED, "increase"), (1, -1, BLUE, "decrease")):
    v = G[G.expected_direction == s].z_centred_plof.values; r = K.loc["height"]; assert len(v) == r[f"n_{l}"], (len(v), r[f"n_{l}"])
    d = np.array([np.exp(-.5 * ((v - q) / .35) ** 2).sum() for q in v]); b.scatter(x + rng.uniform(-1, 1, len(v)) * .34 * d / d.max(), v, s=9 if s > 0 else 4, color=c, alpha=.75 if s > 0 else .28, lw=0, zorder=2)
    m = r[f"mean_{l}"]; b.plot([x - .4, x + .4], [m, m], color=SURF, lw=3.4, zorder=1.5); b.plot([x - .4, x + .4], [m, m], color=INK, lw=2, zorder=4, solid_capstyle="butt")
b.set_xlim(-.55, 1.55); b.set_ylim(-7.2, 8.6); b.set_yticks([-6, -3, 0, 3, 6], ["−6", "−3", "0", "3", "6"]); b.set_ylabel("Carriers: shorter  ←  $\\it{z}$  →  taller", labelpad=2)
b.set_xticks([]); b.tick_params(axis="x", length=0)
b.plot([0, 0, 1, 1], [7.1, 7.4, 7.4, 7.1], color=INK, lw=.6); b.text(.5, 7.6, IT + p_text(K.loc["height"].p_one_sided), fontsize=7.5, ha="center", va="bottom")
bf = axes_mm(fig, 96, 73, 28, 18.5); bf.set_xlim(-.55 * 28 / 2.1, 1.55 * 28 / 2.1); bf.set_ylim(18.5, 0); bf.set_axis_off()      # figures are symbols, not to scale
for x, hh, f, t_ in ((0, 12.2, RED, "Tall (16)"), (28 / 2.1, 7.6, BLUE, "Short (456)")): person(bf, x, 13.2 - hh, hh, f); bf.text(x, 16.2, t_, fontsize=7, ha="center", va="center")
NAM = {"sitheight": "Sitting height", "urate": "Urate", "chol": "Cholesterol", "ldl": "LDL", "glucose": "Glucose", "wbc": "White cells", "mcv": "Red cell size", "plt": "Platelets", "ebmd": "Bone density", "phosphate": "Phosphate"}
Q = K.drop("height").sort_values("p_one_sided"); e = axes_mm(fig, 144, 17, 24, 60); e.axvline(0, color=MUTED, lw=.6, zorder=1); e.spines["left"].set_visible(False)
for i, (t, r) in enumerate(Q.iterrows()):
    ok = r.contrast > 0; e.plot([r.mean_decrease, r.mean_increase], [i, i], color="#c9c8c3", lw=2.2, zorder=1, solid_capstyle="butt")
    e.scatter([r.mean_decrease], [i], s=24, color=BLUE, ec=SURF, lw=.4, zorder=3); e.scatter([r.mean_increase], [i], s=24, color=RED, ec=SURF, lw=.4, zorder=3)
    e.text(1.36, i, p_text(r.p_one_sided), transform=e.get_yaxis_transform(), fontsize=7, ha="right", va="center", color=INK if r.p_one_sided < .05 else MUTED)
e.set_ylim(9.7, -.6); e.set_xlim(-2.2, 1.3); e.set_yticks(range(len(Q)), [NAM[t] for t in Q.index]); e.tick_params(axis="y", length=0); [t.set_color(INK) for t in e.get_yticklabels()]
e.set_xticks([-2, -1, 0, 1], ["−2", "−1", "0", "1"]); e.set_xlabel("Carriers: mean $\\it{z}$")
fig.text(176.6 / (W2 / MM), 1 - 14 / 155, "$\\it{P}$", fontsize=7, ha="right", va="center", color=INK2)
for x, c, t in ((96, RED, "Disease raises the trait"), (134, BLUE, "Disease lowers the trait")):
    fig.text(x / (W2 / MM), 1 - 9.2 / 155, "●", color=c, fontsize=8, va="center", fontfamily="DejaVu Sans"); fig.text((x + 3.6) / (W2 / MM), 1 - 9.2 / 155, t, fontsize=7, va="center")

fig.text(176.6 / (W2 / MM), 1 - 3 / 155, "1,830 genes, " + IT + p_text(U0.p_wald), fontsize=7.5, ha="right", va="center")
# ---------- C variant damage ----------
heading(fig, 1, 98, "C", "More damage, larger difference")
X = pd.read_csv(RES / "cache" / "alphamissense" / "alphamissense_variants_backman.tsv.gz", sep="\t", dtype={"ch": str}); X["zo"] = np.where(X.amflip, -X.z, X.z)
X.loc[X.plof, "zo"] = np.where(X.loc[X.plof, "lflip"], -X.loc[X.plof, "z"], X.loc[X.plof, "z"])
X["cls"] = pd.cut(X.am, [-.01, .34, .564, 1.01], labels=[0, 1, 2]).astype(float); X.loc[X.plof, "cls"] = 3
X = X[X.cls.notna() & X.trait.isin(K.index)]; C = X.groupby(["s", "cls"]).zo.agg(["mean", "sem", "size"]); print(C.round(4))
T4 = read("06_variant_damage/alphamissense_uk_biobank.tsv").set_index("test").loc["T17-4 bidirectional"]
c = axes_mm(fig, 14, 104, 62, 31); c.axhline(0, color=MUTED, lw=.6, zorder=1)
for s, f in ((1, RED), (-1, BLUE)):
    q = C.loc[s]; x = q.index.values
    c.fill_between(x, 0, q["mean"], color=f, alpha=.13, lw=0); c.plot(x, q["mean"], color=f, lw=1.6, zorder=3)
    c.errorbar(x, q["mean"], yerr=1.96 * q["sem"], fmt="o", color=f, ms=5, mec=SURF, mew=.5, elinewidth=.9, zorder=4)
c.set_xlim(-.25, 3.25); c.set_ylim(-.1, .2); c.set_yticks([-.1, 0, .1, .2], ["−0.1", "0", "0.1", "0.2"]); c.set_ylabel("Carriers: mean $\\it{z}$", labelpad=2)
c.set_xticks(range(4), ["Benign\nmissense", "Ambiguous\nmissense", "Pathogenic\nmissense", "Loss of\nfunction"]); c.text(-.15, .178, "11 traits, " + IT + p_text(T4.p), fontsize=7.5, va="center")

c.text(2.95, .03, "Disease raises the trait", fontsize=7, ha="right", va="center"); c.text(2.95, -.088, "Disease lowers the trait", fontsize=7, ha="right", va="center")
k_ = axes_mm(fig, 14, 144.5, 62, 3.2); k_.set_xlim(-.25, 3.25); k_.set_ylim(0, 1); k_.set_axis_off()      # wedge: increasing damage
from matplotlib.patches import Polygon
cls = k_.imshow(np.linspace(0, 1, 256)[None], extent=(-.2, 3.2, 0, 1), cmap=LinearSegmentedColormap.from_list("k", ["#e4e3df", INK]), aspect="auto"); po = Polygon([(-.2, 0), (3.2, 0), (3.2, 1)], fc="none", ec="none"); k_.add_patch(po); cls.set_clip_path(po); k_.set_xlim(-.25, 3.25); k_.set_ylim(0, 1)
fig.text(45 / (W2 / MM), 1 - 150.3 / HF, "Predicted damage to the protein", fontsize=7, ha="center", va="center")
# ---------- D cohorts ----------
heading(fig, 86, 98, "D", "Replicated in three cohorts")
gh = read("05_replication/genes_and_health_direction_tests.tsv").set_index("analysis").loc["mask A (pLoF)"]; fg = read("05_replication/finngen_test_4.tsv").set_index("test").loc["FG plof"]
bj = read("05_replication/biobank_japan_test_4.tsv").set_index("test").loc["BBJ plof"]; uk = read("04_direction_test/direction_models.tsv").iloc[0]
x2 = read("05_replication/finngen_vs_biobank_japan.tsv").query("test == 'X2' and set == 'plof'").iloc[0]
R = [("UK Biobank", "UK, discovery", uk.dz, uk.p_wald), ("Genes & Health", "British South Asian", gh.dz, gh.p), ("FinnGen", "Finnish", fg.dz, fg.p), ("BioBank Japan", "Japanese", bj.dz, bj.p)]
d = axes_mm(fig, 116, 104, 47, 31); d.set_xlim(0, 6.2); d.set_ylim(3.6, -.6); d.axvspan(0, 1.645, color=NULLBAND, lw=0, zorder=0); d.spines["left"].set_color(MUTED)
for i, (n, u, z, p) in enumerate(R):
    f = MUTED if i == 0 else INK; d.plot([0, z], [i, i], color=f, lw=2.2, zorder=2, solid_capstyle="butt"); d.scatter([z], [i], s=42, color=f, zorder=3)
    d.text(-.04, i - .2, n, transform=d.get_yaxis_transform(), fontsize=7.5, ha="right", va="center", fontweight=None); d.text(-.04, i + .22, u, transform=d.get_yaxis_transform(), fontsize=7, ha="right", va="center", color=INK2)
    d.text(1.29, i, p_text(p), transform=d.get_yaxis_transform(), fontsize=7.5, ha="right", va="center")
d.set_yticks([]); d.set_xticks([0, 2, 4, 6]); d.set_xlabel("Agreement with the disease direction ($\\it{Z}$)")
d.plot([3.35, 3.45, 3.45, 3.35], [.75, .75, 3.25, 3.25], color=INK, lw=.6); d.text(3.6, 2, "Combined\n" + IT + p_text(x2.p), fontsize=7.5, fontweight="bold", va="center", linespacing=1.25)
pd.DataFrame(R, columns=["cohort", "ancestry", "Z", "P"]).to_csv(SOURCE / "fig2D.tsv", sep="\t", index=False)
print(pd.DataFrame(R)); print(x2.p, T4.p, M.p_wald)
save(fig, "fig2")
