"""Carrier effect relative to the patient effect beyond height (pre-specified: prespecification/PRAEREG_h2.md).

Question: do carriers show a small positive fraction of the patient effect (h = beta_het / beta_hom > 0) also for traits
other than height, and does it differ between organ systems?

Inputs:  data/h_beyond_height/patient_values.tsv (patient values read from the literature for 96 pairs selected without
         looking at carrier effects; data/h_beyond_height/selected_pairs.tsv), Genebass pLoF burden results and the
         AstraZeneca PheWAS portal (RC_DATA_DIR), gene annotation (02_gene_sets).
Outputs: 07_effect_size/h_beyond_height.tsv (one row per gene-trait pair), h_beyond_height_tests.tsv,
         h_beyond_height_by_organ.tsv

h = beta_het / beta_hom, truncated to [-2, 2], for |beta_hom| >= 0.5. beta_het is the AstraZeneca per-carrier estimate
(European ancestry, protein-truncating variants) where available, otherwise sign(beta) * z / sqrt(carriers) * 0.767 from
Genebass. SE(h) = 1 / (sqrt(carriers) * |beta_hom|); one value per gene (inverse-variance mean over traits).
H.1 (primary): weighted signed-rank test of h > 0, weight 1/SE, 100,000 sign flips, one-sided; success P < 0.05;
     not testable with fewer than 20 genes.
H.2: the same test for 0.5 - h > 0.
H.3 (descriptive): weighted mean h per organ system with bootstrap 95% CI (>= 3 genes) and Cochran's Q.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm, rankdata, wilcoxon

from rcarriers import config

K_GENEBASS = 0.767     # calibration of Genebass z/sqrt(carriers) to the AstraZeneca scale
MIN_GENES = 20
CAP_H = 2.0            # symmetric, so that the sign test stays valid under the null
ORGAN = {"ldl": "lipids", "chol": "lipids", "hdl": "lipids", "tg": "lipids", "urate": "kidney", "phosphate": "kidney",
         "bili": "liver", "albumin": "liver", "hb": "blood", "mcv": "blood", "ebmd": "skeletal", "fev1": "lung", "fvc": "lung"}
OUT = config.results("07_effect_size")


def weighted_signed_rank(h, w, b=100_000, rng=None):
    r = rankdata(np.abs(h)); s = np.sign(h); a = w * r * (s != 0); obs = float(np.sum(a * s)); hits = 0
    for k in range(0, b, 20_000):
        m = min(20_000, b - k)
        hits += int(np.sum(rng.choice([-1.0, 1.0], size=(m, len(h))) @ a >= obs - 1e-12))
    return obs, (hits + 1) / (b + 1)


def per_gene(X):
    X = X.assign(iv=1 / X.se ** 2)
    g = X.groupby("symbol").apply(lambda d: pd.Series({
        "h": np.sum(d.h * d.iv) / d.iv.sum(), "se": 1 / np.sqrt(d.iv.sum()), "pairs": len(d),
        "organ": d.organ.iloc[0], "carriers": d.carriers.max()}), include_groups=False).reset_index()
    g["w"] = 1 / g.se
    return g


def estimate(g, boot=10_000, rng=None):
    iv = g.w.values ** 2; h = g.h.values; m = np.sum(h * iv) / iv.sum()
    idx = rng.integers(0, len(g), size=(boot, len(g)))
    return m, *np.percentile(np.sum(h[idx] * iv[idx], axis=1) / iv[idx].sum(axis=1), [2.5, 97.5])


def analysis(X, name, rng):
    g = per_gene(X); out = {"analysis": name, "pairs": len(X), "genes": len(g)}
    if len(g) < MIN_GENES:
        out["note"] = "not testable (< 20 genes)"; return out
    _, p1 = weighted_signed_rank(g.h.values, g.w.values, rng=rng)
    m, lo, hi = estimate(g, rng=rng)
    out.update({"weighted_mean_h": m, "ci_low": lo, "ci_high": hi, "median_h": g.h.median(),
                "q25_h": g.h.quantile(.25), "q75_h": g.h.quantile(.75), "share_h_positive": (g.h > 0).mean(),
                "p_h1_weighted": p1, "p_wilcoxon": wilcoxon(g.h.values, alternative="greater").pvalue})
    return out


def beta_het(T):
    ann = pd.read_csv(config.results("02_gene_sets") / "gene_annotation.tsv.gz", sep="\t",
                      usecols=["gene_id", "symbol", "carriers_plof"])
    rows = []
    for t in sorted(T.trait.unique()):
        g = pd.read_csv(config.GENEBASS_DIR / f"genebass_{t}_plof.tsv.gz", sep="\t")[
            ["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna().drop_duplicates("gene_id").merge(ann, on="gene_id")
        g = g[g.carriers_plof >= 5]
        g["b_gb"] = np.sign(g.BETA_Burden) * norm.isf(g.Pvalue_Burden.clip(1e-300) / 2) / np.sqrt(g.carriers_plof)
        f = config.AZPHEWAS_DIR / f"az_{t}_ptv.tsv.gz"
        if f.exists():
            az = pd.read_csv(f, sep="\t")
            g = g.merge(az[az.ancestry == "European"][["gene_name", "beta"]].rename(columns={"gene_name": "symbol", "beta": "b_az"}),
                        on="symbol", how="left")
        else:
            g["b_az"] = np.nan
        g["trait"] = t; rows.append(g)
    G = pd.concat(rows)
    G["b_het"] = G.b_az.fillna(K_GENEBASS * G.b_gb)
    G["source_het"] = np.where(G.b_az.notna(), "AstraZeneca", "Genebass")
    return T.merge(G[["symbol", "trait", "b_het", "source_het", "carriers_plof"]], on=["symbol", "trait"], how="left")


rng = np.random.default_rng(2026)
T = pd.read_csv(config.REPO_DIR / "data" / "h_beyond_height" / "patient_values.tsv", sep="\t")
T = T[(T.status == "found") & T.sds_patients.notna()].copy()
T["symbol"] = T.pair.str.rsplit("_", n=1).str[0]; T["trait"] = T.pair.str.rsplit("_", n=1).str[1]; T["organ"] = T.trait.map(ORGAN)
X = beta_het(T).dropna(subset=["b_het"])
X = X[X.sds_patients.abs() >= 0.5].copy()
X["carriers"] = X.carriers_plof
X["h"] = (X.b_het / X.sds_patients).clip(-CAP_H, CAP_H)
X["se"] = 1 / (np.sqrt(X.carriers) * X.sds_patients.abs()); X["w"] = 1 / X.se
X["main_analysis"] = (X.treated == "no") & (X.acute == "no")
main = X[X.main_analysis]

E = [analysis(main, "main analysis (H.1)", rng)]
g = per_gene(main)
E[0]["p_h2_below_half"] = weighted_signed_rank(0.5 - g.h.values, g.w.values, rng=rng)[1]
top2 = g.assign(infl=g.w * g.h.abs()).nlargest(2, "infl").symbol.tolist()
sensitivity = {
    f"without {', '.join(top2)}": main[~main.symbol.isin(top2)],
    "adults only": main[main.age_group == "adults"],
    "without UK Biobank child reference": main[~main.conversion.str.startswith("e ")],
    "without capped SDS": main[main.sds_patients.abs() < 8],
    "AstraZeneca estimates only": main[main.source_het == "AstraZeneca"],
    "Genebass estimates only": main[main.source_het == "Genebass"],
    "first and second reading agree": main[main.second_reading == "same"],
    "including treated or acute values": X,
}
E += [analysis(d, n, rng) for n, d in sensitivity.items()]
w = g.w.values.copy()
for _ in range(50):
    w = np.minimum(w, 0.1 * w.sum())
E.append({"analysis": "weight per gene <= 10%", "genes": len(g), "p_h1_weighted": weighted_signed_rank(g.h.values, w, rng=rng)[1]})

rows, parts = [], []
# same order as the original German analysis (Blut, Knochen, Leber, Lipide, Lunge, Niere), so that bootstrap draws match
ORDER = ["blood", "skeletal", "liver", "lipids", "lung", "kidney"]
for o, d in sorted(main.groupby("organ"), key=lambda x: ORDER.index(x[0])):
    gg = per_gene(d); row = {"organ": o, "genes": len(gg), "pairs": len(d), "median_h": gg.h.median()}
    if len(gg) >= 3:
        m, lo, hi = estimate(gg, rng=rng)
        row.update({"weighted_mean_h": m, "ci_low": lo, "ci_high": hi}); parts.append((m, 1 / np.sqrt((gg.w.values ** 2).sum())))
    rows.append(row)
m = np.array([a for a, _ in parts]); se = np.array([s for _, s in parts]); wq = 1 / se ** 2
q = float(np.sum(wq * (m - np.sum(wq * m) / wq.sum()) ** 2))
O = pd.DataFrame(rows).assign(cochran_q=q, df=len(m) - 1, p_heterogeneity=chi2.sf(q, len(m) - 1))

X.to_csv(OUT / "h_beyond_height.tsv", sep="\t", index=False, lineterminator="\n")
pd.DataFrame(E).to_csv(OUT / "h_beyond_height_tests.tsv", sep="\t", index=False, lineterminator="\n")
O.to_csv(OUT / "h_beyond_height_by_organ.tsv", sep="\t", index=False, lineterminator="\n")
print(pd.DataFrame(E).to_string(index=False)); print(O.to_string(index=False))
