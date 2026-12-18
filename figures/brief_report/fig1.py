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

FH = 110
fig = plt.figure(figsize=(W, FH * MM)); FW = W / MM
def t_mm(x, y, s, **k): fig.text(x / FW, 1 - y / FH, s, **{**dict(fontsize=6, va="center", color=INK2), **k})
# ---------- A people (one row) ----------
heading(fig, .5, 2.2, "A", "Most people are carriers")
a = axes_mm(fig, .5, 5, 73, 9.4); a.set_xlim(0, 73); a.set_ylim(9.4, 0); a.set_axis_off()
for k in range(20): person(a, 1.9 + k * 3.65, .2, 9, GREEN if k < 15 else LIGHT_GREY)
for j, s in enumerate(("About 3 in 4 carry a", "loss-of-function variant in", "a recessive disease gene")): t_mm(77, 6.4 + j * 2.6, s, color=INK, fontsize=6.5)

# ---------- B carriers and patients ----------
heading(fig, .5, 18, "B", "Carriers show a faint version of the disease")
n = len(T); TOP, Z = 27, 5.05; HB = n * Z + 1.2; k_mm = HB / (n + .25); XO, WO, XC = 35, 36, 78
o = axes_mm(fig, XO, TOP, WO, HB); lim = 8.4
o.set_xlim(-lim, lim); o.set_ylim(n + .15, -.1); o.set_yticks([]); o.spines["left"].set_visible(False)
txt = axes_mm(fig, 0, TOP, 108.8, HB); txt.set_xlim(0, 108.8); txt.set_ylim(n + .15, -.1); txt.set_axis_off(); txt.patch.set_alpha(0)
n_same = int(T.same_direction.sum())
from matplotlib.patches import Ellipse
for i, r in T.iterrows():
    y = i + .5; s = int(np.sign(r.sds_patients)); v = int(np.sign(r.b_het))
    o.add_patch(Rectangle((0, y - .34), r.sds_patients, .68, fc=LIGHT[s], ec="none", zorder=1))
    o.add_patch(Rectangle((0, y - .17), r.b_het, .34, fc=FULL[v], ec="none", zorder=3))
    txt.text(4.6, y - .25, DISEASE[r.symbol], fontsize=6.5, va="center"); txt.text(4.6, y + .25, r.symbol, fontsize=6, style="italic", color=INK2, va="center")
    m = axes_mm(fig, .6, TOP + (y + .1) * k_mm - 2.4, 2.6, 4.8); m.set_xlim(-22.5, 22.5); m.set_ylim(100, 0); m.set_axis_off(); person(m, 0, 0, 100, LIGHT_GREY)
    lx, ly = POSITION[r.organ]; m.scatter([lx], [ly], s=4, color=FULL[s], lw=0, zorder=3)
    side = -s * .35
    o.text(side, y, TRAIT_NAME[r.trait], fontsize=6, va="center", ha="left" if s < 0 else "right", color=INK) if r.same_direction else o.text(.5, y, TRAIT_NAME[r.trait], fontsize=6, va="center", ha="left")
    rx = 1.8; ry = rx / k_mm                                   # pedigree symbol, filled from the bottom up to the fraction h
    u = Ellipse((XC, y), 2 * rx, 2 * ry, fc=SURF, ec=INK, lw=.6, zorder=3); txt.add_patch(u)
    if r.same_direction:
        t = np.linspace(-1, 1, 4001); fl = np.cumsum(np.sqrt(1 - t ** 2)); fl /= fl[-1]; ho = t[np.searchsorted(fl, r.h)]
        f = Rectangle((XC - rx, y - ho * ry), 2 * rx, (1 + ho) * ry, fc=INK, ec="none", zorder=4); txt.add_patch(f); f.set_clip_path(u)
        capped = abs(r.sds_patients) >= 8
        txt.text(XC + 3, y, f"{'≤' if capped else ''}{100 * r.h:.0f}%", fontsize=6.5, fontweight="bold", va="center")
    else: txt.text(XC + 3, y, "opposite", fontsize=6, va="center", color=INK2)
    txt.text(108.8, y, p_text(r.p), fontsize=6.5, va="center", ha="right")
o.axvline(0, color=INK, lw=.5, zorder=4); o.axhline(n_same, color=MUTED, lw=.4, ls=(0, (3, 2)))
for x0, x1 in ((74, 108.8),): txt.plot([x0, x1], [n_same] * 2, color=MUTED, lw=.4, ls=(0, (3, 2)))
o.set_xticks([-8, -4, 0, 4, 8], ["−8", "−4", "0", "4", "8"]); o.set_xlabel("Difference from the population (SD)", labelpad=1.5)
t_mm(XC + 2, 21.7, "Carrier effect,", ha="center"); t_mm(XC + 2, 24.2, "patient = 100%", ha="center"); t_mm(108.8, 24.2, "$\\it{P}$ (carriers)", ha="right")
for x, w, hh, f, s in ((XO, 5, 3.4, (LIGHT[-1], LIGHT[1]), "Patients"), (XO + 18, 5, 1.6, (FULL[-1], FULL[1]), "Carriers")):
    for j in (0, 1): fig.patches.append(Rectangle(((x + j * w / 2) / FW, 1 - (23 + hh / 2) / FH), w / 2 / FW, hh / FH, transform=fig.transFigure, fc=f[j], ec="none"))
    t_mm(x + w + 1, 23, s, color=INK, fontsize=6.5)

# ---------- C height to scale ----------
YC = 82.2
heading(fig, .5, YC, "C", "The typical effect is about 1%")
h = np.sort(height_pairs.h.values * 100); med = np.median(h); dt, dp = 9.3 * height_pairs.b_het.median(), 9.3 * height_pairs.sds_patients.median()
print(f"C: {len(h)} genes, median {med:.2f}%, carriers {dt:.2f} cm, patients {dp:.1f} cm, range {h.min():.1f} to {h.max():.1f}")
c = axes_mm(fig, .5, YC + 2, 56, 25.5); c.set_xlim(0, 56); c.set_ylim(25.5, 0); c.set_axis_off(); CM = 12.5 / 168; GROUND = 22.6; X3 = (8, 25, 42)     # 168 cm = mean height, everything to scale
top = GROUND - 168 * CM; c.plot([1, 55], [top, top], color=MUTED, lw=.5, ls=(0, (3, 2)), zorder=1)
for x, d, f, nm in zip(X3, (0, dt, dp), (LIGHT_GREY, GREEN, INK), ("Noncarrier", "Carrier", "Patient")):
    H = (168 + d) * CM; person(c, x, GROUND - H, H, f, zorder=2); c.text(x, 24.5, nm, fontsize=6.5, fontweight="bold", ha="center", va="center")
c.text(X3[2] + 3, top + 3.8, "−36 cm", fontsize=6.5, fontweight="bold", va="center")
LENS_X, LENS_Y, LENS_R, ENLARGE = X3[1], 3.9, 3.6, 40                                                        # lens, 40 times
li = Circle((LENS_X, LENS_Y), LENS_R, fc=SURF, ec=INK, lw=.7, zorder=5); c.add_patch(li); y_t = LENS_Y - .9
g_ = person(c, LENS_X, y_t - dt * CM * ENLARGE, (168 + dt) * CM * ENLARGE, GREEN, zorder=6); g_.set_clip_path(li)   # top of the head, truly enlarged 40 times
q, = c.plot([LENS_X - LENS_R, LENS_X + LENS_R], [y_t, y_t], color=MUTED, lw=.6, ls=(0, (3, 2)), zorder=7); q.set_clip_path(li); c.add_patch(Circle((LENS_X, LENS_Y), LENS_R, fc="none", ec=INK, lw=.7, zorder=8))
c.plot([LENS_X, LENS_X], [LENS_Y + LENS_R, top - .4], color=INK, lw=.5, zorder=4)
c.text(LENS_X + LENS_R + 1, LENS_Y - 1.1, "−0.4 cm", fontsize=6.5, fontweight="bold", va="center"); c.text(LENS_X + LENS_R + 1, LENS_Y + 1.6, "40× enlarged", fontsize=6, va="center", color=INK2)
e = axes_mm(fig, 63, YC + 13.5, 43, 2.6); e.set_xlim(-7, 103); e.set_ylim(-1, 1); e.set_yticks([]); e.spines["left"].set_visible(False)
e.scatter(h, np.zeros(len(h)), s=6, color=GREEN, alpha=.45, lw=0, zorder=3, clip_on=False); e.scatter([100], [0], s=12, color=INK, zorder=3, clip_on=False)
e.set_xticks([0, 50, 100], ["0", "50%", "100%"]); e.set_xlabel("Patient effect reached by carriers", labelpad=1.5)
t_mm(84.5, YC + 10, "40 genes, median 1.2%, $\\it{P}$ = " + p_text(2.0111e-4), ha="center", color=INK)
save(fig, "fig1")
