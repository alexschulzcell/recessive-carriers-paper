"""Fig. 1: carriers show a faint version of the disease.
A  Share of UK Biobank participants with a pLoF variant in at least one recessive disease gene that is also on a published
   gene list (Kirk et al. or Fridman et al.); genes are assumed to be independent.
B  Fixed rule, no selection by hand: all gene-trait pairs with a published patient value (height and literature analysis,
   07_effect_size/03; h beyond height, 07_effect_size/09), carrier association P < 0.05 / number of pairs; for each gene,
   the pair with the smallest P. Genes with the opposite direction are shown as well.
C  h for height, 40 genes (07_effect_size/04).
Inputs: results of 02_gene_sets, 03_organ_matched_test, 07_effect_size, 11_supplemental_tables. Outputs: fig1.pdf/png,
source_data/fig1B.tsv."""
import numpy as np, pandas as pd
from matplotlib.patches import Circle, Rectangle, FancyBboxPatch
from common import *
from body import person, body, POSITION
apply_style()
R2 = RES
H2 = RES / "07_effect_size" / "h_beyond_height.tsv"; N = 394841
GREEN, LIGHT_GREY = "#14805a", "#d9d8d3"; LIGHT = {1: "#f6c9c8", -1: "#c3daf6"}; FULL = {1: RED, -1: BLUE}

# ---------- data ----------
A = pd.read_csv(R2 / "11_supplemental_tables/association_table.tsv.gz", sep="\t"); A = A[A.variant_class == "pLoF"]
g = A.groupby("gene_id").carriers.max()
recessive = set(pd.read_csv(R2 / "03_organ_matched_test/organ_fractions_recessive.tsv.gz", sep="\t").gene_id)
listed = set(pd.read_csv(R2 / "02_gene_sets/published_gene_lists.tsv", sep="\t").gene_id)
share = lambda s: 1 - np.exp(np.log1p(-s / N).sum())
gl, ga = g[g.index.isin(recessive & listed)], g[g.index.isin(recessive)]
print(f"A: {len(gl)} genes {share(gl):.3f}; all {len(ga)} genes {share(ga):.3f}")

S = ["symbol", "trait", "patients_n", "sds_patients", "b_het", "carriers_plof", "h", "source", "analysis"]
r1 = pd.read_csv(R2 / "07_effect_size/dominance_coefficient.tsv", sep="\t").rename(columns={"pmid": "source"}).assign(analysis="R1")
height_pairs = r1[(r1.trait == "height") & (r1.sds_patients.abs() >= .5)]
h2 = pd.read_csv(H2, sep="\t").query("main_analysis").rename(columns={"source_file": "source"}).assign(analysis="H2")
B = pd.concat([h2[S], r1[r1.sds_patients.abs() >= .5][S]], ignore_index=True).drop_duplicates(["symbol", "trait"])
B = B.merge(A[["symbol", "trait", "p", "organ"]], on=["symbol", "trait"]); n_pairs = len(B); threshold = .05 / n_pairs
B["same_direction"] = B.sds_patients * B.b_het > 0
sig = B[B.p < threshold]; T = sig.sort_values("p").drop_duplicates("symbol")
print(f"B: {n_pairs} pairs, threshold {threshold:.1e}, {len(sig)} pairs ({sig.same_direction.sum()} same direction), {len(T)} genes ({T.same_direction.sum()} same direction); P < 0.05: {B[B.p < .05].same_direction.sum()}/{(B.p < .05).sum()}")
T = T.sort_values(["same_direction", "p"], ascending=[False, True]).reset_index(drop=True)
print(T.round(3).to_string())
T.to_csv(SOURCE / "fig1B.tsv", sep="\t", index=False)
DISEASE = {"SLC22A12": "Renal hypouricemia", "TMPRSS6": "Iron-refractory anemia", "LCAT": "LCAT deficiency", "ABCG5": "Sitosterolemia",
      "ABCG8": "Sitosterolemia", "POR": "POR deficiency", "NPR3": "Tall stature", "TFR2": "Hemochromatosis", "PLOD2": "Bruck syndrome"}
TRAIT_NAME = {"urate": "Urate", "mcv": "Red cell size", "hdl": "HDL cholesterol", "ldl": "LDL cholesterol", "height": "Height", "hb": "Hemoglobin"}

fig = plt.figure(figsize=(W2, 112 * MM))
# ---------- A people ----------
heading(fig, 1, 3, "A", "Most people are carriers")
a = axes_mm(fig, 1, 7, 50, 33); a.set_xlim(0, 50); a.set_ylim(33, 0); a.set_axis_off()
for k in range(20): person(a, 2.9 + (k % 10) * 4.9, .4 + (k // 10) * 12.7, 11.7, GREEN if k < 15 else LIGHT_GREY)
a.text(.6, 28, "About 3 in 4 carry a loss-of-function", fontsize=7.5, va="center"); a.text(.6, 31.4, "variant in a recessive disease gene", fontsize=7.5, va="center")

# ---------- C height to scale ----------
heading(fig, 1, 46, "C", "The typical effect is about 1%")
h = np.sort(height_pairs.h.values * 100); med = np.median(h); dt, dp = 9.3 * height_pairs.b_het.median(), 9.3 * height_pairs.sds_patients.median()
print(f"C: {len(h)} genes, median {med:.2f}%, carriers {dt:.2f} cm, patients {dp:.1f} cm, range {h.min():.1f} to {h.max():.1f}")
c = axes_mm(fig, 1, 49, 50, 46); c.set_xlim(0, 50); c.set_ylim(46, 0); c.set_axis_off(); CM = 26.5 / 168; GROUND = 41.5; X3 = (8, 24.5, 41)     # 168 cm = mean height, everything to scale
top = GROUND - 168 * CM; c.plot([1, 49], [top, top], color=MUTED, lw=.6, ls=(0, (3, 2)), zorder=1)
for x, d, f, n in zip(X3, (0, dt, dp), (LIGHT_GREY, GREEN, INK), ("Noncarrier", "Carrier", "Patient")):
    H = (168 + d) * CM; person(c, x, GROUND - H, H, f, zorder=2); c.text(x, 44.2, n, fontsize=7.5, fontweight="bold", ha="center", va="center")
c.text(X3[2], top + 2.9, "−36 cm", fontsize=8, fontweight="bold", ha="center", va="center")
LENS_X, LENS_Y, LENS_R, ENLARGE = X3[1], 6.4, 5.6, 25                                                        # lens, 25 times
li = Circle((LENS_X, LENS_Y), LENS_R, fc=SURF, ec=INK, lw=.9, zorder=5); c.add_patch(li); y_t = LENS_Y - 1.6
g_ = person(c, LENS_X, y_t - dt * CM * ENLARGE, (168 + dt) * CM * ENLARGE, GREEN, zorder=6); g_.set_clip_path(li)   # top of the head, truly enlarged 25 times
q, = c.plot([LENS_X - LENS_R, LENS_X + LENS_R], [y_t, y_t], color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=7); q.set_clip_path(li); c.add_patch(Circle((LENS_X, LENS_Y), LENS_R, fc="none", ec=INK, lw=.9, zorder=8))
c.plot([LENS_X, LENS_X], [LENS_Y + LENS_R, top - .5], color=INK, lw=.7, zorder=4)
c.text(LENS_X + LENS_R + 1.2, LENS_Y - 1.2, "−0.4 cm", fontsize=8, fontweight="bold", va="center"); c.text(LENS_X + LENS_R + 1.2, LENS_Y + 2.1, "25× enlarged", fontsize=7, va="center", color=INK2)
e = axes_mm(fig, 3, 98.6, 46, 3.4); e.set_xlim(-7, 103); e.set_ylim(-1, 1); e.set_yticks([]); e.spines["left"].set_visible(False)
e.scatter(h, np.zeros(len(h)), s=13, color=GREEN, alpha=.45, lw=0, zorder=3, clip_on=False); e.scatter([100], [0], s=26, color=INK, zorder=3, clip_on=False)
e.set_xticks([0, 50, 100], ["0", "50%", "100%"]); e.set_xlabel("Patient effect reached by carriers", labelpad=1.5)
fig.text(24.5 / (W2 / MM), 1 - 97.3 / 112, "40 genes, median 1.2%, $\\it{P}$ = " + p_text(2.0111e-4), fontsize=7, va="center", ha="center")

# ---------- B carriers and patients ----------
heading(fig, 57, 3, "B", "Carriers show a faint version of the disease")
n = len(T); Z = 8.95; X0 = 57; o = axes_mm(fig, 95, 17, 46, n * Z + 2); lim = 8.4
o.set_xlim(-lim, lim); o.set_ylim(n + .15, -.1); o.set_yticks([]); o.spines["left"].set_visible(False)
txt = axes_mm(fig, X0, 17, 120, n * Z + 2); txt.set_xlim(X0, X0 + 120); txt.set_ylim(n + .15, -.1); txt.set_axis_off(); txt.patch.set_alpha(0)
n_same = int(T.same_direction.sum())
for i, r in T.iterrows():
    y = i + .5; s = int(np.sign(r.sds_patients)); v = int(np.sign(r.b_het))
    o.add_patch(Rectangle((0, y - .34), r.sds_patients, .68, fc=LIGHT[s], ec="none", zorder=1))
    o.add_patch(Rectangle((0, y - .17), r.b_het, .34, fc=FULL[v], ec="none", zorder=3))
    txt.text(X0 + 5.2, y - .19, DISEASE[r.symbol], fontsize=7.5, va="center"); txt.text(X0 + 5.2, y + .2, r.symbol, fontsize=7, style="italic", color=INK2, va="center")
    m = axes_mm(fig, X0, 17 + (n * Z + 2) * (y + .1) / (n + .25) - 4, 3.6, 8); m.set_xlim(-22.5, 22.5); m.set_ylim(100, 0); m.set_axis_off(); person(m, 0, 0, 100, LIGHT_GREY)
    lx, ly = POSITION[r.organ]; m.scatter([lx], [ly], s=10, color=FULL[s], lw=0, zorder=3)
    side = -s * .35
    o.text(side, y, TRAIT_NAME[r.trait], fontsize=7, va="center", ha="left" if s < 0 else "right", color=INK) if r.same_direction else o.text(.5, y, TRAIT_NAME[r.trait], fontsize=7, va="center", ha="left")
    # pedigree symbol, filled from the bottom up to the fraction h
    xc = X0 + 91; b = fig.get_figheight(); rx = 2.5; ry = rx / Z
    from matplotlib.patches import Ellipse
    u = Ellipse((xc, y), 2 * rx, 2 * ry, fc=SURF, ec=INK, lw=.8, zorder=3); txt.add_patch(u)
    if r.same_direction:
        t = np.linspace(-1, 1, 4001); fl = np.cumsum(np.sqrt(1 - t ** 2)); fl /= fl[-1]; ho = t[np.searchsorted(fl, r.h)]
        f = Rectangle((xc - rx, y - ho * ry), 2 * rx, (1 + ho) * ry, fc=INK, ec="none", zorder=4); txt.add_patch(f); f.set_clip_path(u)
        capped = abs(r.sds_patients) >= 8
        txt.text(xc + 4.2, y, f"{'≤' if capped else ''}{100 * r.h:.0f}%", fontsize=8, fontweight="bold", va="center")
    else: txt.text(xc + 4.2, y, "opposite", fontsize=7, va="center", color=INK2)
    txt.text(X0 + 120, y, p_text(r.p), fontsize=7.5, va="center", ha="right")
o.axvline(0, color=INK, lw=.6, zorder=4); o.axhline(n_same, color=MUTED, lw=.5, ls=(0, (3, 2))); txt.plot([X0, X0 + 37], [n_same] * 2, color=MUTED, lw=.5, ls=(0, (3, 2))); txt.plot([X0 + 85, X0 + 120], [n_same] * 2, color=MUTED, lw=.5, ls=(0, (3, 2)))
o.set_xticks([-8, -4, 0, 4, 8], ["−8", "−4", "0", "4", "8"]); o.set_xlabel("Difference from the population (SD)")
FW, FH = W2 / MM, fig.get_figheight() / MM
def t_mm(x, y, s, **k): fig.text(x / FW, 1 - y / FH, s, **{**dict(fontsize=7, va="center", color=INK2), **k})
t_mm(X0 + 91 + 2, 12, "Carrier effect,", ha="center"); t_mm(X0 + 91 + 2, 15, "patient = 100%", ha="center"); t_mm(X0 + 120, 15, "$\\it{P}$ (carriers)", ha="right")
for x, w, hh, f, s in ((95, 6, 4.4, (LIGHT[-1], LIGHT[1]), "Patients"), (119, 6, 2.0, (FULL[-1], FULL[1]), "Carriers")):
    for j in (0, 1): fig.patches.append(Rectangle(((x + j * w / 2) / FW, 1 - (13 + hh / 2) / FH), w / 2 / FW, hh / FH, transform=fig.transFigure, fc=f[j], ec="none"))
    t_mm(x + w + 1.2, 13, s, color=INK, fontsize=7.5)
save(fig, "fig1")
