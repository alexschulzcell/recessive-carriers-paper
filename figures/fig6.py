"""Figure 6. Example: recessive skeletal dysplasia genes and height (exploratory analyses).

A  Height enrichment of skeletal gene sets against matched control genes (10_skeletal_example/height_enrichment_min10.tsv).
B  Fraction of recessive dysplasia genes with a height association by Gene Ontology class, UK Biobank pLoF and exome-chip
   coding variants (10_skeletal_example/go_class_height_associations.tsv; 05_replication/exome_chip_go_class_height.tsv).
C  Height difference per pLoF carrier (AstraZeneca PheWAS) for recessive matrix genes and three dominant growth genes
   (10_skeletal_example/gene_by_trait_table.tsv).
D  Height against IGF-1 association, with reference genes of the growth hormone-IGF-1 axis; E leg share of the height
   effect; F s_het (Genebass burden results in RC_DATA_DIR; 10_skeletal_example/shet_merged.tsv.gz).
Source data: figures/source_data/fig6.tsv.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy.stats import mannwhitneyu, norm
from statsmodels.stats.multitest import multipletests

from rcarriers import config
from style import (GRID, INK, INK2, MM, MUTED, NULLBAND, RED, RES, SURF, VARIANT_CLASS, VIOLET, W2, apply_style, axes_mm,
                   null_band, panel_letters, save, write_source_data)

apply_style()
SKY = "#56b4e9"   # cilium: sky blue instead of green (red and green are hard to tell apart with deuteranopia)
GO_CLASS = {"MATRIX": (RED, "Matrix"), "CILIUM": (SKY, "Cilium"), "LYSO": (VIOLET, "Lysosome"), "other": (MUTED, "Other")}
HATCH = {"MATRIX": None, "CILIUM": "////", "LYSO": "....", "other": None}
source = []


def p_label(p):
    if p < 1e-3:
        m, e = f"{p:.0e}".split("e")
        return f"P = {m}×10$^{{{int(e)}}}$"
    return f"P = {p:.2g}" if p < 0.01 else f"P = {p:.2f}"


def genebass(trait, s="plof"):
    g = pd.read_csv(config.GENEBASS_DIR / f"genebass_{trait}_{s}.tsv.gz", sep="\t")[["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna()
    g["z"] = np.sign(g.BETA_Burden) * norm.isf(g.Pvalue_Burden.clip(1e-300) / 2)
    return g.set_index("gene_id")


# ================= data =================
A = pd.read_csv(RES / "10_skeletal_example/shet_merged.tsv.gz", sep="\t")
H, SI, IG = genebass("height"), genebass("sitheight"), genebass("igf1")
# leg share of the height effect (as 10_skeletal_example/10_leg_length_and_igf1.py, pLoF); SD of height 9.3 cm, of sitting height 4.8 cm
x = A[["gene_id", "symbol", "set", "category", "keep_plof", "carriers_plof"]] \
    .merge(H[["BETA_Burden", "Pvalue_Burden", "z"]], left_on="gene_id", right_index=True) \
    .merge(SI[["BETA_Burden"]].rename(columns={"BETA_Burden": "b_s"}), left_on="gene_id", right_index=True)
x = x[(x.keep_plof == True) & (x.carriers_plof >= 10)]  # noqa: E712
x["leg"] = (x.BETA_Burden * 9.3 - x.b_s * 4.8) / (x.BETA_Burden * 9.3)
LEG = x[x.Pvalue_Burden < 1e-3].copy()
in_nosology = LEG.set.isin(["AR_nos", "AD_nos", "nos_other"])
p_leg = mannwhitneyu(LEG[in_nosology].leg, LEG[~in_nosology].leg).pvalue
# IGF-1
y = A[["gene_id", "symbol", "set", "category"]].merge(H[["z", "Pvalue_Burden"]].rename(columns={"z": "z_h"}), left_on="gene_id", right_index=True) \
    .merge(IG[["z"]].rename(columns={"z": "z_igf"}), left_on="gene_id", right_index=True)
IGF = y[y.Pvalue_Burden < 1e-3].copy()
# s_het
S = A[(A.set == "AR_nos") & A.z_height_plof.notna()].copy()
S["q"] = multipletests(2 * norm.sf(S.z_height_plof.abs()), method="fdr_bh")[1]
S["hit"] = S.q < 0.05
SK = A[A.set == "AR_nos"]

fig = plt.figure(figsize=(W2, 148 * MM))
R1, R2 = 12, 92

# ---------- A skeletal gene sets ----------
E = pd.read_csv(RES / "10_skeletal_example/height_enrichment_min10.tsv", sep="\t")
E = E[(E.stat == "z2") & (E.ctrl == "pool")]
rows = [("AR_nos", "height", "AR dysplasia"), ("AR_skelsyndr", "height", "AR other skeletal"),
        ("AR_nonskel", "height", "AR non-skeletal"), ("AD_nos", "height", "AD dysplasia"),
        ("AR_nos", "bmi", "AR dysplasia"), ("AR_nos", "ldl", "AR dysplasia")]
ypos = [0, 1, 2, 3, 4.6, 5.6]
axenr = axes_mm(fig, 36, R1, 22, 47)
ax = axenr
null_band(ax)
for j, (m, (c, mk, lab)) in enumerate(VARIANT_CLASS.items()):
    v = [E[(E.bset == m) & (E.test == s) & (E.pheno == p)].dz.values[0] for s, p, _ in rows]
    ax.scatter(v, np.array(ypos) + (j - 1) * 0.24, s=10, marker=mk, color=c, edgecolor=SURF, lw=0.3, zorder=3, label=lab)
    source += [dict(panel="A", gene_set=s, trait=p, mask=m, z=val) for (s, p, _), val in zip(rows, v)]
n = {s: E[(E.bset == "plof") & (E.test == s) & (E.pheno == "height")].n.values[0] for s, _, _ in rows}
ax.set_yticks(ypos, [f"{lab} ({n[s]:,})" for s, _, lab in rows])
ax.invert_yaxis()
ax.set_ylim(6.1, -0.6)
for (y0, y1, t) in [(-0.3, 3.3, "Height"), (4.3, 4.9, "BMI"), (5.3, 5.9, "LDL")]:
    ax.plot([8.3, 8.3], [y0, y1], color=INK2, lw=0.6, clip_on=False)
    ax.text(8.7, (y0 + y1) / 2, t, rotation=90, ha="left", va="center", fontsize=5.2, color=INK2)
ax.set_xlim(-2.5, 8)
ax.set_xticks([0, 4, 8])
ax.set_xlabel("Height enrichment vs\nmatched controls (Z)")
ax.legend(loc="lower left", bbox_to_anchor=(-1.0, 1.0), ncol=3, borderaxespad=0.2, columnspacing=0.6, handletextpad=0.2)

# ---------- B Gene Ontology classes ----------
GOC = pd.read_csv(RES / "10_skeletal_example/go_class_height_associations.tsv", sep="\t")
GOC = GOC[(GOC.trait == "height") & (GOC["mask"] == "plof") & (GOC.gene_set == "AR_nos")].set_index("go_class")
CHIP = pd.read_csv(RES / "05_replication/exome_chip_go_class_height.tsv", sep="\t").set_index("go_class")
order = ["MATRIX", "CILIUM", "LYSO", "other"]
groups = [("UKB\npLoF", [(k, GOC.fraction_p_below_0_05[k], int(GOC.n_genes[k])) for k in order],
           f"adj. OR {GOC.adjusted_odds_ratio_matrix['MATRIX']:.1f}\n{p_label(GOC.p_matrix['MATRIX'])}"),
          ("Exome chip\ncoding", [(k, CHIP.fraction_p_below_0_05[k], int(CHIP.n_genes[k])) for k in order],
           f"vs cilium + lysosome\nP = {CHIP.p['MATRIX vs CILIUM+LYSO, one-sided Fisher']:.3f}")]
axd = axes_mm(fig, 82, R1, 48, 46)
ax = axd
pos, gx = 0, []
for lab, bars, stat in groups:
    xs = pos + np.arange(len(bars)) * 0.9
    for xx, (k, v, nn) in zip(xs, bars):
        ax.bar(xx, v * 100, width=0.78, facecolor=GO_CLASS[k][0], edgecolor=SURF, hatch=HATCH[k], lw=0, zorder=2)
        ax.text(xx, v * 100 + 1.2, f"{v * 100:.0f}", fontsize=5, ha="center", va="bottom", color=INK2)
        ax.text(xx, -2.0, str(nn), fontsize=5, ha="center", va="top", color=MUTED)
        source.append(dict(panel="B", data=lab.replace("\n", " "), go_class=k, fraction=v, n=nn))
    gx.append((xs[0], xs[-1], lab))
    top = max(v for _, v, _ in bars) * 100 + 9      # bracket matrix vs the others
    ax.plot([xs[0], xs[0], xs[-1], xs[-1]], [top - 1.5, top, top, top - 1.5], color=INK2, lw=0.5)
    ax.text((xs[0] + xs[-1]) / 2, top + 0.8, stat, fontsize=5, ha="center", va="bottom", color=INK2, linespacing=1.0)
    pos = xs[-1] + 1.5
ax.set_xticks([(a + b) / 2 for a, b, _ in gx], [lab for _, _, lab in gx])
ax.tick_params(axis="x", length=0, pad=13)
ax.set_xlim(-0.6, pos - 1.0)
ax.set_ylim(0, 66)
ax.set_ylabel("Genes with a height\nassociation (%)")
ax.text(-0.6, -2.0, "n", fontsize=5, ha="right", va="top", color=MUTED)
handles = [Patch(facecolor=GO_CLASS[k][0], edgecolor=SURF, hatch=HATCH[k], lw=0, label=GO_CLASS[k][1]) for k in order]
ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=4, fontsize=5, borderaxespad=0.2, columnspacing=0.7, handlelength=1.2)
ax.text(1.0, 1.13, "exploratory", transform=ax.transAxes, fontsize=5, color=MUTED, style="italic", ha="right", va="bottom")

# ---------- C examples: height per pLoF carrier (AstraZeneca PheWAS) ----------
GT = pd.read_csv(RES / "10_skeletal_example/gene_by_trait_table.tsv", sep="\t").drop_duplicates("symbol").set_index("symbol")
genes = [("SERPINH1", "MATRIX"), ("DDR2", "MATRIX"), ("CHSY1", "MATRIX"), ("XYLT1", "MATRIX"), ("CREB3L1", "MATRIX"),
         ("NPR2", "ref"), ("IHH", "ref"), ("ACAN", "ref")]
yg = [0, 1, 2, 3, 4, 6.2, 7.2, 8.2]
axg = axes_mm(fig, 153, R1, 23, 46)
ax = axg
for (g, k), yy in zip(genes, yg):
    v = round(GT.loc[g, "az_height_ptv_beta"], 2)    # as reported (two decimals)
    col = RED if k == "MATRIX" else MUTED
    ax.plot([0, v], [yy, yy], color=col, lw=1.0, solid_capstyle="butt", zorder=2)
    ax.scatter(v, yy, s=8, color=col, zorder=3)
    ax.text(v - 0.07, yy, f"{v:.2f}".replace("-", "−"), fontsize=5, color=INK2, ha="right", va="center")
    source.append(dict(panel="C", symbol=g, group=k, height_per_carrier_sd=GT.loc[g, "az_height_ptv_beta"],
                       se=GT.loc[g, "az_height_ptv_se"], p=GT.loc[g, "az_height_ptv_p"]))
ax.axvline(0, color=MUTED, lw=0.5)
ax.set_yticks(yg, [g for g, _ in genes], style="italic")
ax.set_ylim(8.8, -1.6)
for t in ax.get_yticklabels()[5:]:
    t.set_color(MUTED)
ax.set_xlim(-2.55, 0.15)
ax.set_xticks([-2, -1, 0])
ax.set_xlabel("Height per pLoF\ncarrier (SD)")
for yy, t in [(-1.05, "AR matrix"), (5.15, "Dominant genes")]:
    ax.text(0.03, yy, t, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.5, color=INK2)

# ---------- D height against IGF-1 ----------
axe = axes_mm(fig, 15, R2, 50, 44)
ax = axe
ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
ax.axvline(0, color=MUTED, lw=0.5, zorder=1)
rest = IGF[IGF.set != "AR_nos"]
ax.scatter(rest.z_h.clip(-12, 12), rest.z_igf.clip(-10, 10), s=3, color=GRID, lw=0, zorder=2, label=f"Other height genes ({len(rest)})")
dysplasia = IGF[IGF.set == "AR_nos"]
for k, sub in dysplasia.groupby(dysplasia.category == "MATRIX"):
    ax.scatter(sub.z_h, sub.z_igf, s=10, marker="s" if k else "o", color=RED if k else INK2, edgecolor=SURF, lw=0.3, zorder=4,
               label=f"AR dysplasia, matrix ({len(sub)})" if k else f"AR dysplasia, other ({len(sub)})")
by_symbol = IGF.set_index("symbol")
label_pos = {"SCUBE3": (-11.6, 4.3, "left"), "COL27A1": (-5.4, 5.3, "left"), "IGF1R": (-8.2, 6.6, "right"), "PAPPA2": (-5.1, 8.8, "left"),
             "GHRH": (-11.6, -4.6, "left"), "GHSR": (-5.2, -5.6, "left")}
for s_, (lx, ly, ha_) in label_pos.items():
    if s_ in by_symbol.index:
        r = by_symbol.loc[s_]
        reference = s_ in ("IGF1R", "PAPPA2", "GHRH", "GHSR")
        if reference:
            ax.scatter(r.z_h, r.z_igf, s=10, marker="D", facecolor=SURF, edgecolor=INK, lw=0.6, zorder=5)
        ax.annotate(s_, (r.z_h, r.z_igf), xytext=(lx, ly), textcoords="data", fontsize=5, style="italic",
                    color=INK if reference else INK2, ha=ha_, va="center",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.4, shrinkA=1, shrinkB=2.5) if s_ in ("SCUBE3", "COL27A1", "GHRH") else None)
source += [dict(panel="D", symbol=r.symbol, gene_set=r.set, go_class=r.category, z_height=r.z_h, z_igf1=r.z_igf) for r in IGF.itertuples()]
ax.scatter([], [], s=10, marker="D", facecolor=SURF, edgecolor=INK, lw=0.6, label="GH/IGF-1 axis (reference)")
ax.set_xlim(-12, 9)
ax.set_ylim(-8, 10)
ax.set_xlabel("Height association (z, pLoF)")
ax.set_ylabel("IGF-1 association (z)")
ax.text(0.6, 9.4, "← End-organ: IGF-1 ↑", fontsize=5, color=INK2, ha="left", va="center")
ax.text(0.6, -7.4, "← Hormonal: IGF-1 ↓", fontsize=5, color=INK2, ha="left", va="center")
ax.legend(loc="lower left", bbox_to_anchor=(-0.2, 1.0), ncol=2, fontsize=5, borderaxespad=0.2, columnspacing=0.7, handlelength=0.8)

# ---------- E leg share ----------
axl = axes_mm(fig, 84, R2, 27, 44)
ax = axl
other, nosology, ar = LEG[~in_nosology].leg, LEG[in_nosology], LEG[LEG.set == "AR_nos"]
p_ar = mannwhitneyu(ar.leg, LEG[LEG.set != "AR_nos"].leg).pvalue
rng = np.random.default_rng(5)     # horizontal jitter of the display only
ax.boxplot([other.clip(0, 1.2)], positions=[0], widths=0.5, showfliers=False, patch_artist=True,
           boxprops=dict(facecolor=NULLBAND, edgecolor=INK2, lw=0.5), medianprops=dict(color=INK, lw=0.8),
           whiskerprops=dict(color=INK2, lw=0.5), capprops=dict(color=INK2, lw=0.5))
for _, r in nosology.iterrows():
    is_ar = r.set == "AR_nos"
    ax.scatter(1 + rng.uniform(-0.15, 0.15), min(r.leg, 1.2), s=9, marker="s" if r.category == "MATRIX" else "o",
               color=(RED if r.category == "MATRIX" else INK2) if is_ar else SURF, edgecolor=INK2 if not is_ar else SURF, lw=0.4, zorder=3)
ax.hlines(nosology.leg.median(), 0.72, 1.28, color=INK, lw=0.8, zorder=4)
ax.text(0, 1.03, f"{other.median():.2f}", ha="center", va="bottom", color=INK2)
ax.text(1, 1.03, f"{nosology.leg.median():.2f}", ha="center", va="bottom", color=INK2)
ax.plot([0, 0, 1, 1], [1.13, 1.16, 1.16, 1.13], color=INK2, lw=0.5)
ax.text(0.5, 1.17, f"P = {p_leg:.3f}", ha="center", va="bottom", color=INK2)
ax.set_xticks([0, 1], [f"Other\nheight\ngenes ({len(other)})", f"Nosology\ngenes\n({len(nosology)})"])
ax.set_xlim(-0.5, 1.6)
ax.set_ylim(0.15, 1.27)
ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_ylabel("Leg share of height effect")
source += [dict(panel="E", symbol=r.symbol, gene_set=r.set, go_class=r.category, leg_share=r.leg) for r in LEG.itertuples()]
source.append(dict(panel="E", symbol="Nosology vs other genes", p=p_leg))
source.append(dict(panel="E", symbol="recessive dysplasia genes vs other genes", p=p_ar))

# ---------- F s_het ----------
axs = axes_mm(fig, 127, R2, 49, 44)
ax = axs
box_groups = [("Effect", S[S.hit].post_mean, INK2), ("No effect", S[~S.hit].post_mean, MUTED),
              ("Matrix", SK[SK.category == "MATRIX"].post_mean, RED), ("Cilium", SK[SK.category == "CILIUM"].post_mean, SKY),
              ("Lyso-\nsome", SK[SK.category == "LYSO"].post_mean, VIOLET)]
xp = [0, 1.1, 2.6, 3.7, 4.8]
for (lab, v, col), xx in zip(box_groups, xp):
    lv = np.log10(v)
    ax.boxplot([lv], positions=[xx], widths=0.55, showfliers=False, patch_artist=True,
               boxprops=dict(facecolor=SURF, edgecolor=col, lw=0.6), medianprops=dict(color=col, lw=1.0),
               whiskerprops=dict(color=col, lw=0.5), capprops=dict(color=col, lw=0.5))
    ax.scatter(xx + rng.uniform(-0.17, 0.17, len(lv)), lv, s=2.2, color=col, alpha=0.6, lw=0, zorder=3)
    med = np.median(v)
    ax.text(xx, -0.25, (f"{med:.3f}" if med >= 0.01 else f"{med:.4f}").lstrip("0"), fontsize=5, ha="center", va="bottom", color=INK2)
    source.append(dict(panel="F", group=lab.replace("-\n", ""), median_shet=med, n=len(v)))
pa = mannwhitneyu(S[S.hit].post_mean, S[~S.hit].post_mean, alternative="greater").pvalue
pb = mannwhitneyu(SK[SK.category == "MATRIX"].post_mean, SK[SK.category.isin(["CILIUM", "LYSO"])].post_mean, alternative="greater").pvalue
for (x0, x1, p) in [(0, 1.1, pa), (2.6, 4.8, pb)]:
    ax.plot([x0, x0, x1, x1], [0.05, 0.12, 0.12, 0.05], color=INK2, lw=0.5)
    ax.text((x0 + x1) / 2, 0.16, p_label(p), fontsize=5, ha="center", va="bottom", color=INK2)
ax.set_xticks(xp, [f"{lab}\n({len(v)})" for lab, v, _ in box_groups], fontsize=5)
ax.set_xlim(-0.55, 5.35)
ax.set_ylim(-4.6, 0.7)
ax.set_yticks([-4, -3, -2, -1, 0], ["10$^{-4}$", "10$^{-3}$", "10$^{-2}$", "10$^{-1}$", "1"])
ax.set_ylabel("Selection against\nheterozygotes, s$_{het}$")
ax.set_xlabel("AR dysplasia genes: height\nassociation (left) | GO class (right)")

panel_letters(fig, [[(axenr, "a"), (axd, "b"), (axg, "c")], [(axe, "d"), (axl, "e"), (axs, "f")]])
write_source_data(source, "fig6")
save(fig, "fig6")
