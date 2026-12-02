"""Organ-matched enrichment (test 1) as a regression model, with stratified permutation and effect-size outcomes.

Added for the AJHG revision (reviewer requests; post hoc sensitivity analyses on the data of `03_organ_matched_test/01_gene_trait_matrix.py`). Same genes,
traits, organ assignment and variant filters as `03_organ_matched_test/01_gene_trait_matrix.py`/`03_organ_matched_test/03_enrichment_sources_of_bias.py`.

Model. For gene g and trait t let y_gt be the association statistic (main: squared burden z, capped at 50) and
x_gt = 1 if t belongs to an organ assigned to g (organ-matched pair), else 0. We fit
    y_gt = a_g + b_t + delta * x_gt + e_gt
with gene and trait fixed effects (two-way within estimator for the unbalanced gene x trait matrix, by alternating
projections). a_g absorbs everything that is constant within a gene (number of carriers, constraint, coding length);
b_t absorbs everything constant within a trait (sample size, polygenicity, measurement scale). delta is the mean excess of
y in organ-matched over mismatched pairs of the same gene and trait. With a complete matrix the estimator equals the
difference of the doubly centred means used in `03_organ_matched_test/01_gene_trait_matrix.py`/`03_organ_matched_test/03_enrichment_sources_of_bias.py`.
Uncertainty: 95% CI and two-sided Wald P from cluster-robust standard errors (clusters = genes); P values from permutation
of the organ-label sets between genes (B = 1000), (i) free, as in `03_organ_matched_test/01_gene_trait_matrix.py`/`03_organ_matched_test/03_enrichment_sources_of_bias.py`, and (ii) within strata of LOEUF decile x coding-length
quintile x carrier-number quintile (reviewer 2, point 15).
Outcomes (reviewer 1 point 2, reviewer 2 points 2 and 14): z^2 capped at 50 (main), z^2 uncapped, z^2 capped at 25,
|z| / sqrt(carriers) (effect-size proxy on the SD scale), and |beta| of the burden test (winsorised at its 99th
percentile). Carriers: carriers_final from `02_gene_sets/03_rare_variant_carriers.py` when available, else N * (1 - exp(-2 * CAF)) from the gene QC.
Heterogeneity by power: delta within tertiles of carrier number (gene sets split; permutation within the tertile).

Helpers: fe_models.py.
Inputs: 03_organ_matched_test/organ_fractions_recessive.tsv.gz, 02_gene_sets/gene_annotation.tsv.gz, Genebass burden files, optionally
02_gene_sets/rare_variant_carriers.tsv. Outputs: 03_organ_matched_test/enrichment_models.tsv, 03_organ_matched_test/enrichment_per_organ.tsv and the log.
Call: python workflow/03_organ_matched_test/02_enrichment_models.py
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from rcarriers import definitions
from rcarriers import config
from rcarriers import fe_models as fe

B = 1000
N = 394841
ORGANS = list(definitions.ORGAN_TRAITS)
TRAITS = [t for v in definitions.ORGAN_TRAITS.values() for t in v]
T2O = {t: o for o, ts in definitions.ORGAN_TRAITS.items() for t in ts}
C = np.array([[1.0 if T2O[t] == o else 0.0 for t in TRAITS] for o in ORGANS])   # organ x trait

annotation = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t").set_index("gene_id")
of = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
members = of[of.frac >= 0.2]
GENES = sorted(set(members.gene_id))
L = np.array([[1.0 if o in s else 0.0 for o in ORGANS]
              for s in [set(members[members.gene_id == g].organ) for g in GENES]])  # gene x organ

rare_file = config.results("02_gene_sets/rare_variant_carriers.tsv")
if rare_file.exists():
    rare = pd.read_csv(rare_file, sep="\t").set_index("gene_id")
    CARRIER_SOURCE = "rare variants (`02_gene_sets/03_rare_variant_carriers.py`)"
else:
    rare = None
    CARRIER_SOURCE = "gene-QC CAF (N * (1 - exp(-2 * CAF)))"
print(f"Genes: {len(GENES)}; traits: {len(TRAITS)}; carriers from {CARRIER_SOURCE}", flush=True)


def carriers(mask):
    if rare is not None:
        return rare[f"carriers_final_{mask}"].reindex(GENES).values.astype(float)
    return annotation[f"carriers_{mask}"].reindex(GENES).values.astype(float)


def load(mask):
    """Gene x trait matrices of signed z and beta (QC pass, >= 10 carriers as in `03_organ_matched_test/01_gene_trait_matrix.py`/`03_organ_matched_test/03_enrichment_sources_of_bias.py`)."""
    z, b = {}, {}
    ok = annotation[(annotation[f"keep_{mask}"] == True) & (annotation[f"carriers_{mask}"] >= 10)].index  # noqa: E712
    for t in TRAITS:
        g = pd.read_csv(config.GENEBASS_DIR / f"genebass_{t}_{mask}.tsv.gz", sep="\t")[
            ["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna().drop_duplicates("gene_id").set_index("gene_id")
        g = g[g.index.isin(ok)]
        z[t] = np.sign(g.BETA_Burden) * norm.isf(g.Pvalue_Burden.clip(1e-300) / 2)
        b[t] = g.BETA_Burden
    return (pd.DataFrame(z).reindex(index=GENES, columns=TRAITS).values,
            pd.DataFrame(b).reindex(index=GENES, columns=TRAITS).values)


def strata(car):
    return fe.strata(annotation, GENES, car)


def test(Y, M, rng, groups=None, rows=None):
    """delta, CI and permutation P (free or within groups) on the gene subset rows."""
    if rows is not None:
        Y, M, Lg = Y[rows], M[rows], L[rows]
    else:
        Lg = L
    d, se = fe.fit(Y, (Lg @ C > 0).astype(float), M)
    Y_t = fe.within(Y, M)
    perm = np.empty(B)
    for i in range(B):
        p = rng.permutation(len(Lg)) if groups is None else fe.permute_within(len(Lg), groups, rng)
        perm[i] = fe.delta_given_within_y(Y_t, (Lg[p] @ C > 0).astype(float), M)
    return dict(delta=d, ci_low=d - 1.96 * se, ci_high=d + 1.96 * se, p_wald=2 * norm.sf(abs(d / se)),
                perm_mean=perm.mean(), perm_sd=perm.std(),
                dz=(d - perm.mean()) / perm.std(), p=(1 + (perm >= d).sum()) / (B + 1), n_genes=int((M.sum(1) > 0).sum()),
                n_pairs=int(M.sum()))


out = []
for mask in ["plof", "mislc", "syn"]:
    Z, BETA = load(mask)
    car = carriers(mask)
    M = np.isfinite(Z)
    outcomes = {
        "z2_cap50 (main)": np.minimum(Z ** 2, 50),
        "z2_uncapped": Z ** 2,
        "z2_cap25": np.minimum(Z ** 2, 25),
        "abs_z_per_sqrt_carriers": np.abs(Z) / np.sqrt(car)[:, None],
        "abs_beta_winsorised": np.minimum(np.abs(BETA), np.nanpercentile(np.abs(BETA), 99)),
    }
    print(f"\n[{mask}]", flush=True)
    for k, (name, Y) in enumerate(outcomes.items()):
        Mk = M & np.isfinite(Y)
        r = test(Y, Mk, np.random.default_rng(520 + k))
        out.append(dict(mask=mask, outcome=name, permutation="free", **r))
        print(f"  {name:26s} free       delta {r['delta']:+.4f} (95% CI {r['ci_low']:+.4f} to {r['ci_high']:+.4f}) "
              f"dz {r['dz']:+5.1f} p {r['p']:.4f}  genes {r['n_genes']} pairs {r['n_pairs']}", flush=True)
        if name.endswith("(main)") or name == "abs_z_per_sqrt_carriers":
            r = test(Y, Mk, np.random.default_rng(530 + k), groups=strata(car))
            out.append(dict(mask=mask, outcome=name, permutation="stratified LOEUF x CDS x carriers", **r))
            print(f"  {name:26s} stratified delta {r['delta']:+.4f} dz {r['dz']:+5.1f} p {r['p']:.4f}", flush=True)
    # heterogeneity by power: carrier tertiles
    Y = outcomes["z2_cap50 (main)"]
    tert = pd.qcut(pd.Series(car), 3, labels=False, duplicates="drop").values
    for q in range(3):
        rows = np.where(tert == q)[0]
        r = test(Y, M, np.random.default_rng(540 + q), rows=rows)
        lab = f"carrier tertile {q + 1} (median {np.nanmedian(car[rows]):.0f})"
        out.append(dict(mask=mask, outcome="z2_cap50 (main)", permutation=f"free, {lab}", **r))
        print(f"  z2_cap50 {lab:34s} delta {r['delta']:+.4f} (95% CI {r['ci_low']:+.4f} to {r['ci_high']:+.4f}) "
              f"dz {r['dz']:+5.1f} p {r['p']:.4f} genes {r['n_genes']}", flush=True)

# Per organ (reviewer 2, point 28): delta for the organ-matched pairs of one organ at a time (x = gene in organ o and trait
# of organ o), all traits per organ, main outcome; with all genes and without the recessive skeletal dysplasia genes of the
# nosology that are not purely recessive by HPO (added to the recessive set only through the nosology).
pure = annotation.protein_coding & (annotation.hpo_ar == 1) & (annotation.hpo_ad != 1) & (annotation.hpo_xl != 1)
added = set(annotation[(annotation.set == "AR_nos") & ~pure].index)
keep_rows = np.array([g not in added for g in GENES])
print(f"\nPer organ; genes added only through the nosology: {int((~keep_rows).sum())}", flush=True)
organ_rows = []
for mask in ["plof", "mislc"]:
    Z, _ = load(mask)
    Y = np.minimum(Z ** 2, 50)
    M = np.isfinite(Y)
    for label, rows in [("all genes", np.arange(len(GENES))), ("without nosology-added genes", np.where(keep_rows)[0])]:
        Yr, Mr, Lr = Y[rows], M[rows], L[rows]
        Y_t = fe.within(Yr, Mr)
        for j, o in enumerate(ORGANS):
            X = np.outer(Lr[:, j], C[j])
            if X.sum() == 0:
                continue
            d, se = fe.fit(Yr, X, Mr)
            rng = np.random.default_rng(550 + j)
            perm = np.array([fe.delta_given_within_y(Y_t, np.outer(Lr[rng.permutation(len(Lr)), j], C[j]), Mr)
                             for _ in range(B)])
            organ_rows.append(dict(mask=mask, genes=label, organ=o, n_genes_in_organ=int(Lr[:, j].sum()), delta=d,
                                   ci_low=d - 1.96 * se, ci_high=d + 1.96 * se, p_wald=2 * norm.sf(abs(d / se)),
                                   dz=(d - perm.mean()) / perm.std(), p=(1 + (perm >= d).sum()) / (B + 1)))
    R = pd.DataFrame([r for r in organ_rows if r["mask"] == mask])
    for label in ["all genes", "without nosology-added genes"]:
        x = R[R.genes == label].sort_values("dz", ascending=False)
        print(f"  [{mask}] {label:30s} " + " | ".join(f"{r.organ} {r.dz:+.1f}" for r in x.itertuples()), flush=True)
pd.DataFrame(organ_rows).to_csv(config.results("03_organ_matched_test/enrichment_per_organ.tsv"), sep="\t", index=False,
                                float_format="%.5g")

pd.DataFrame(out).to_csv(config.results("03_organ_matched_test/enrichment_models.tsv"), sep="\t", index=False, float_format="%.5g")
