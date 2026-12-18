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
HF = 110
fig = plt.figure(figsize=(W, HF * MM)); FW = W / MM
def t_mm(x, y, s, **k): return fig.text(x / FW, 1 - y / HF, s, **{**dict(fontsize=6, va="center", color=INK), **k})

# ---------- A body ----------
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, PathPatch, Polygon
from body import body, person
heading(fig, .5, 2.2, "A", "Strongest where the disease strikes")
O = read("03_organ_matched_test/enrichment_per_organ.tsv").query("mask == 'plof' and genes == 'all genes'").set_index("organ")
M = read("03_organ_matched_test/enrichment_models.tsv").iloc[0]; assert M["mask"] == "plof" and M.permutation == "free"
EN = {"lipids": "Lipids", "skeletal": "Skeleton", "liver": "Liver", "kidney": "Kidney", "immune": "Immune system", "blood": "Blood", "nervous": "Nervous system",
      "muscle": "Muscle", "circulatory": "Heart, vessels", "lung": "Lung", "glucose": "Glucose"}
P_COLORS = LinearSegmentedColormap.from_list("p", ["#ffffff", "#cdeee0", "#6fcfaa", "#1b9a6c", "#0b5f45", "#053528"]); LMAX = 5
p_color = lambda p: P_COLORS(min(-np.log10(p), LMAX) / LMAX)                        # color = Wald P (log), area = excess z^2
t_mm(.5, 6.6, "All systems, 1,750 genes: " + IT + p_text(M.p_wald), fontsize=6.5); assert M.n_genes == 1750
BH = 50; a = axes_mm(fig, 0, 9.5, 46, BH); a.set_xlim(0, 46); a.set_ylim(BH, 0); a.set_axis_off(); S_, CX, Y0 = .44, 18.5, 1; RF = 1.35
a.add_patch(PathPatch(body(CX, Y0, S_), fc="#e7e6e2", ec="none", zorder=1))
POS = {"nervous": (0, 5.2, 1), "lung": (5.2, 22.5, 1), "circulatory": (1.6, 27.5, 1), "immune": (5.3, 32.3, 1), "kidney": (6.0, 40, 1), "skeletal": (5.2, 68, 1),
       "muscle": (-12.2, 27, -1), "liver": (-4.1, 33.2, -1), "glucose": (-.2, 37.6, -1), "lipids": (-3.1, 45.6, -1), "blood": (-5.4, 62, -1)}       # body units
YL = {"nervous": 2.4, "lung": 7.6, "circulatory": 12.8, "immune": 18, "kidney": 23.2, "skeletal": 31.5, "muscle": 7.6, "liver": 12.8, "glucose": 18, "lipids": 23.2, "blood": 28.4}
for o, (x, y, q) in POS.items():
    r = O.loc[o]; x, y = CX + x * S_, Y0 + y * S_; sig = r.p_wald < .05; ra = max(RF * np.sqrt(max(r.delta, 0)), .42); xl = CX + q * 9.2
    a.plot([x, xl - q * .5], [y, YL[o]], color=MUTED, lw=.4, zorder=2); a.add_patch(Circle((x, y), ra, fc=p_color(r.p_wald) if r.delta > .1 else SURF, ec=INK if r.delta > .1 else MUTED, lw=.45, zorder=3))
    ha = "left" if q > 0 else "right"; a.text(xl, YL[o] - 1.2, EN[o], fontsize=6, ha=ha, va="center"); a.text(xl, YL[o] + 1.3, IT + p_text(r.p_wald), fontsize=6, ha=ha, va="center", color=INK if sig else MUTED)
# legends: color left, size right of the legs
a.text(.3, 36.2, "$\\it{P}$ value", fontsize=6, va="center", color=INK2)
a.imshow(np.linspace(0, 1, 256)[None], extent=(.3, 14.3, 40.2, 38.2), cmap=P_COLORS, aspect="auto", zorder=2); a.set_xlim(0, 46); a.set_ylim(BH, 0)
a.plot([.3, 14.3, 14.3, .3, .3], [38.2, 38.2, 40.2, 40.2, 38.2], color=INK, lw=.4, zorder=3)
for p, t in ((1, "1"), (.05, "0.05"), (1e-5, "10$^{−5}$")): x = .3 + 14 * -np.log10(p) / LMAX; a.plot([x, x], [40.2, 40.8], color=INK, lw=.4); a.text(x, 42.6, t, fontsize=6, ha="center", va="center", color=INK2)
a.text(25.5, 36.2, "Strength (Δ$\\it{z}$²)", fontsize=6, va="center", color=INK2)
for x, v in ((26.5, .2), (30, 1), (35.2, 3)): a.add_patch(Circle((x, 41), RF * np.sqrt(v), fc=SURF, ec=INK, lw=.45)); a.text(x, 45.6, f"{v:g}", fontsize=6, ha="center", va="center", color=INK2)

# ---------- B direction ----------
XB = 52.5
heading(fig, XB, 2.2, "B", "Same direction as the disease")
U0 = read("04_direction_test/direction_models.tsv").iloc[0]; assert U0["mask"] == "plof" and U0.traits == "all"
G = read("04_direction_test/direction_gene_values.tsv"); G = G[(G.trait == "height") & G.z_centred_plof.notna()]
K = read("04_direction_test/traits_with_both_directions.tsv").query("variant_class == 'pLoF'").set_index("trait")
t_mm(XB, 6.6, "1,830 genes, " + IT + p_text(U0.p_wald), fontsize=6.5)
for y, c, t in ((10, RED, "Disease raises the trait"), (12.7, BLUE, "Disease lowers the trait")):
    t_mm(XB, y, "●", color=c, fontsize=7, fontfamily="DejaVu Sans"); t_mm(XB + 2.8, y, t)
b = axes_mm(fig, XB + 6, 17.5, 16, 26.5); rng = np.random.default_rng(1); b.axhline(0, color=MUTED, lw=.5, zorder=1)
for x, s, c, l in ((0, 1, RED, "increase"), (1, -1, BLUE, "decrease")):
    v = G[G.expected_direction == s].z_centred_plof.values; r = K.loc["height"]; assert len(v) == r[f"n_{l}"], (len(v), r[f"n_{l}"])
    d = np.array([np.exp(-.5 * ((v - q) / .35) ** 2).sum() for q in v]); b.scatter(x + rng.uniform(-1, 1, len(v)) * .36 * d / d.max(), v, s=4 if s > 0 else 1.6, color=c, alpha=.75 if s > 0 else .28, lw=0, zorder=2)
    m = r[f"mean_{l}"]; b.plot([x - .42, x + .42], [m, m], color=SURF, lw=2.6, zorder=1.5); b.plot([x - .42, x + .42], [m, m], color=INK, lw=1.5, zorder=4, solid_capstyle="butt")
b.set_xlim(-.55, 1.55); b.set_ylim(-7.2, 9.4); b.set_yticks([-6, -3, 0, 3, 6], ["−6", "−3", "0", "3", "6"]); b.set_ylabel("Height of carriers ($\\it{z}$)", labelpad=1.5)
b.set_xticks([]); b.tick_params(axis="x", length=0)
b.plot([0, 0, 1, 1], [7.0, 7.4, 7.4, 7.0], color=INK, lw=.5); b.text(.5, 7.7, IT + p_text(K.loc["height"].p_one_sided), fontsize=6, ha="center", va="bottom")
bf = axes_mm(fig, XB + 6, 44.5, 16, 14); bf.set_xlim(-.55 * 16 / 2.1, 1.55 * 16 / 2.1); bf.set_ylim(14, 0); bf.set_axis_off()      # figures are symbols, not to scale
for x, hh, f, t_ in ((0, 7.6, RED, "Tall\n(16)"), (16 / 2.1, 4.8, BLUE, "Short\n(456)")): person(bf, x, 8.2 - hh, hh, f); bf.text(x, 11.3, t_, fontsize=6, ha="center", va="center", linespacing=1.1)
NAM = {"sitheight": "Sitting height", "urate": "Urate", "chol": "Cholesterol", "ldl": "LDL", "glucose": "Glucose", "wbc": "White cells", "mcv": "Red cell size", "plt": "Platelets", "ebmd": "Bone density", "phosphate": "Phosphate"}
Q = K.drop("height").sort_values("p_one_sided"); e = axes_mm(fig, XB + 38, 17.5, 12.5, 32); e.axvline(0, color=MUTED, lw=.5, zorder=1); e.spines["left"].set_visible(False)
for i, (t, r) in enumerate(Q.iterrows()):
    e.plot([r.mean_decrease, r.mean_increase], [i, i], color="#c9c8c3", lw=1.5, zorder=1, solid_capstyle="butt")
    e.scatter([r.mean_decrease], [i], s=9, color=BLUE, ec=SURF, lw=.3, zorder=3); e.scatter([r.mean_increase], [i], s=9, color=RED, ec=SURF, lw=.3, zorder=3)
    t_mm(108.4, 17.5 + 32 * (i + .6) / 10.3, p_text(r.p_one_sided), ha="right", color=INK if r.p_one_sided < .05 else MUTED)
e.set_ylim(9.7, -.6); e.set_xlim(-2.2, 1.3); e.set_yticks(range(len(Q)), [NAM[t] for t in Q.index]); e.tick_params(axis="y", length=0, pad=1.5); [t.set_color(INK) for t in e.get_yticklabels()]
e.set_xticks([-2, -1, 0, 1], ["−2", "−1", "0", "1"]); e.set_xlabel("Carriers: mean $\\it{z}$", labelpad=1.5)
t_mm(108.4, 15.2, "$\\it{P}$", ha="right", color=INK2)

# ---------- C variant damage ----------
YC = 61
heading(fig, .5, YC, "C", "More damage, larger difference")
X = pd.read_csv(RES / "cache" / "alphamissense" / "alphamissense_variants_backman.tsv.gz", sep="\t", dtype={"ch": str}); X["zo"] = np.where(X.amflip, -X.z, X.z)
X.loc[X.plof, "zo"] = np.where(X.loc[X.plof, "lflip"], -X.loc[X.plof, "z"], X.loc[X.plof, "z"])
X["cls"] = pd.cut(X.am, [-.01, .34, .564, 1.01], labels=[0, 1, 2]).astype(float); X.loc[X.plof, "cls"] = 3
X = X[X.cls.notna() & X.trait.isin(K.index)]; C = X.groupby(["s", "cls"]).zo.agg(["mean", "sem", "size"]); print(C.round(4))
T4 = read("06_variant_damage/alphamissense_uk_biobank.tsv").set_index("test").loc["T17-4 bidirectional"]
c = axes_mm(fig, 9, YC + 5, 44, 24); c.axhline(0, color=MUTED, lw=.5, zorder=1)
for s, f in ((1, RED), (-1, BLUE)):
    q = C.loc[s]; x = q.index.values
    c.fill_between(x, 0, q["mean"], color=f, alpha=.13, lw=0); c.plot(x, q["mean"], color=f, lw=1.1, zorder=3)
    c.errorbar(x, q["mean"], yerr=1.96 * q["sem"], fmt="o", color=f, ms=3.2, mec=SURF, mew=.4, elinewidth=.7, zorder=4)
c.set_xlim(-.3, 3.3); c.set_ylim(-.1, .2); c.set_yticks([-.1, 0, .1, .2], ["−0.1", "0", "0.1", "0.2"]); c.set_ylabel("Carriers: mean $\\it{z}$", labelpad=1.5)
c.set_xticks(range(4), ["Benign\nmissense", "Ambiguous\nmissense", "Pathogenic\nmissense", "Loss of\nfunction"]); c.text(-.2, .18, "11 traits, " + IT + p_text(T4.p), fontsize=6.5, va="center")
c.text(3.1, .016, "Disease raises the trait", fontsize=6, ha="right", va="center"); c.text(3.1, -.085, "Disease lowers the trait", fontsize=6, ha="right", va="center")
k_ = axes_mm(fig, 9, YC + 36.5, 44, 2.2); k_.set_axis_off()      # wedge: increasing damage
cls = k_.imshow(np.linspace(0, 1, 256)[None], extent=(-.2, 3.2, 0, 1), cmap=LinearSegmentedColormap.from_list("k", ["#e4e3df", INK]), aspect="auto"); po = Polygon([(-.2, 0), (3.2, 0), (3.2, 1)], fc="none", ec="none"); k_.add_patch(po); cls.set_clip_path(po); k_.set_xlim(-.3, 3.3); k_.set_ylim(0, 1)
t_mm(31, YC + 41, "Predicted damage to the protein", ha="center")

# ---------- D cohorts ----------
XD = 56.5
heading(fig, XD, YC, "D", "Replicated in three cohorts")
gh = read("05_replication/genes_and_health_direction_tests.tsv").set_index("analysis").loc["mask A (pLoF)"]; fg = read("05_replication/finngen_test_4.tsv").set_index("test").loc["FG plof"]
bj = read("05_replication/biobank_japan_test_4.tsv").set_index("test").loc["BBJ plof"]; uk = read("04_direction_test/direction_models.tsv").iloc[0]
x2 = read("05_replication/finngen_vs_biobank_japan.tsv").query("test == 'X2' and set == 'plof'").iloc[0]
R = [("UK Biobank", "UK, discovery", uk.dz, uk.p_wald), ("Genes & Health", "British South Asian", gh.dz, gh.p), ("FinnGen", "Finnish", fg.dz, fg.p), ("BioBank Japan", "Japanese", bj.dz, bj.p)]
d = axes_mm(fig, XD + 22, YC + 6, 19.5, 24); d.set_xlim(0, 6.2); d.set_ylim(3.6, -.6); d.axvspan(0, 1.645, color=NULLBAND, lw=0, zorder=0); d.spines["left"].set_color(MUTED)
for i, (n, u, z, p) in enumerate(R):
    f = MUTED if i == 0 else INK; d.plot([0, z], [i, i], color=f, lw=1.6, zorder=2, solid_capstyle="butt"); d.scatter([z], [i], s=16, color=f, zorder=3)
    d.text(-.05, i - .23, n, transform=d.get_yaxis_transform(), fontsize=6.5, ha="right", va="center"); d.text(-.05, i + .25, u, transform=d.get_yaxis_transform(), fontsize=6, ha="right", va="center", color=INK2)
    t_mm(108.4, YC + 6 + 24 * (i + .6) / 4.2, p_text(p), ha="right", fontsize=6.5)
d.set_yticks([]); d.set_xticks([0, 2, 4, 6]); d.set_xlabel("Agreement with the\ndisease direction ($\\it{Z}$)", labelpad=1.5, linespacing=1.15)
d.plot([3.05, 3.17, 3.17, 3.05], [.75, .75, 3.25, 3.25], color=INK, lw=.5); d.text(3.35, 2, "Combined\n" + IT + p_text(x2.p), fontsize=6.5, fontweight="bold", va="center", linespacing=1.2)
t_mm(108.4, YC + 4.4, "$\\it{P}$", ha="right", color=INK2)
pd.DataFrame(R, columns=["cohort", "ancestry", "Z", "P"]).to_csv(SOURCE / "fig2D.tsv", sep="\t", index=False)
print(pd.DataFrame(R)); print(x2.p, T4.p, M.p_wald)
save(fig, "fig2")
