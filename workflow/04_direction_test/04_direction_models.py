"""Direction concordance (test 2) as a regression model, with stratified and within-trait permutations and effect-size
outcomes.

Added for the AJHG revision (reviewer requests; post hoc sensitivity analyses on the data of `04_direction_test/03_direction_by_gene.py`). Same genes,
traits, direction map (direction_map.py) and variant filters as `04_direction_test/03_direction_by_gene.py`.

Model. Over all recessive genes g (as the centring in `04_direction_test/03_direction_by_gene.py`) and the traits t of the direction map, let y_gt be the
signed burden statistic (main: signed z, |z| capped at sqrt(50)) and s_gt the expected direction from the HPO annotation
of the gene's recessive disease (+1 increase, -1 decrease, 0 no expectation). We fit
    y_gt = a_g + b_t + gamma * s_gt + e_gt
with gene and trait fixed effects (fe_models.py). gamma is the mean shift of carriers in the expected direction, after
removing each gene's overall tendency (e.g. a generic effect of losing the gene on all traits) and each trait's overall
mean. 95% CI and two-sided Wald P from cluster-robust standard errors (genes).
Permutation nulls (B = 1000, one-sided):
  rows:        the direction rows are exchanged between the 1,830 genes with a direction (as `04_direction_test/03_direction_by_gene.py`);
  stratified:  as rows, but only within strata of LOEUF decile x coding-length quintile x carrier-number quintile;
  within-trait: within each trait, the expected directions are exchanged between the genes that have one. This keeps, per
               trait, the number of genes expected to increase and to decrease. A generic effect of gene loss that has
               the same direction for all genes of a trait therefore contributes equally to the observed and to the
               permuted statistic; only the gene-specific part of the direction is tested. Informative only for the
               traits with genes in both directions.
Outcomes: signed z (main), signed z / sqrt(carriers) (effect-size proxy), signed beta (winsorised at the 1st/99th
percentile). Also: the 11 traits with genes in both directions only, and the main outcome adjusted for the synonymous
z of the same gene and trait as a covariate (linkage disequilibrium with nearby common variants can give synonymous
variants a signal in the direction of the disease, e.g. near height GWAS loci; `04_direction_test/05_traits_with_both_directions.py` shows such residual contrasts).

Helpers: fe_models.py, direction_map.py. Inputs as `04_direction_test/03_direction_by_gene.py`, optionally 02_gene_sets/rare_variant_carriers.tsv.
Output: 04_direction_test/direction_models.tsv and the log.
Call: python workflow/04_direction_test/04_direction_models.py
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from rcarriers import config
from rcarriers import fe_models as fe
from rcarriers.direction_map import build_direction_map

B = 1000
dm = build_direction_map()
ann = dm.annotation.set_index("gene_id")
GENES = sorted(dm.recessive_genes)
TRAITS = dm.traits
gi = {g: i for i, g in enumerate(GENES)}
S = np.zeros((len(GENES), len(TRAITS)))
for g, row in zip(dm.genes, dm.S):
    S[gi[g]] = row
DIR_ROWS = np.array([gi[g] for g in dm.genes])
BIDIR = np.array([t in dm.bidirectional_traits for t in TRAITS])

rare_file = config.results("02_gene_sets/rare_variant_carriers.tsv")
rare = pd.read_csv(rare_file, sep="\t").set_index("gene_id") if rare_file.exists() else None
print(f"Genes: {len(GENES)} (with a direction: {len(DIR_ROWS)}); traits: {len(TRAITS)}; carriers from "
      f"{'rare variants (`02_gene_sets/03_rare_variant_carriers.py`)' if rare is not None else 'gene-QC CAF'}", flush=True)


def load(mask):
    ok = ann[(ann[f"keep_{mask}"] == True) & (ann[f"carriers_{mask}"] >= 10)].index  # noqa: E712
    z, b = {}, {}
    for t in TRAITS:
        g = pd.read_csv(config.GENEBASS_DIR / f"genebass_{t}_{mask}.tsv.gz", sep="\t")[
            ["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna().drop_duplicates("gene_id").set_index("gene_id")
        g = g[g.index.isin(ok)]
        z[t] = np.sign(g.BETA_Burden) * np.minimum(norm.isf(g.Pvalue_Burden.clip(1e-300) / 2), np.sqrt(50))
        b[t] = g.BETA_Burden
    Z = pd.DataFrame(z).reindex(index=GENES, columns=TRAITS).values
    Bt = pd.DataFrame(b).reindex(index=GENES, columns=TRAITS).values
    car = (rare[f"carriers_final_{mask}"] if rare is not None else ann[f"carriers_{mask}"]).reindex(GENES).values.astype(float)
    return Z, Bt, car


def within_trait_perm(Sx, rng):
    P = Sx.copy()
    for j in range(Sx.shape[1]):
        r = np.where(Sx[:, j] != 0)[0]
        P[r, j] = Sx[rng.permutation(r), j]
    return P


def test(Y, M, Sx, kind, rng, groups=None):
    g, se = fe.fit(Y, Sx, M)
    Y_t = fe.within(Y, M)
    perm = np.empty(B)
    for i in range(B):
        if kind == "within-trait":
            P = within_trait_perm(Sx, rng)
        else:
            P = Sx.copy()
            p = rng.permutation(len(DIR_ROWS)) if groups is None else fe.permute_within(len(DIR_ROWS), groups, rng)
            P[DIR_ROWS] = Sx[DIR_ROWS[p]]
        perm[i] = fe.delta_given_within_y(Y_t, P, M)
    return dict(gamma=g, ci_low=g - 1.96 * se, ci_high=g + 1.96 * se, p_wald=2 * norm.sf(abs(g / se)),
                perm_mean=perm.mean(), perm_sd=perm.std(),
                dz=(g - perm.mean()) / perm.std(), p=(1 + (perm >= g).sum()) / (B + 1),
                n_pairs_with_direction=int(((Sx != 0) & M).sum()))


out = []
for mask in ["plof", "mislc", "syn"]:
    Z, BETA, car = load(mask)
    M = np.isfinite(Z)
    lo, hi = np.nanpercentile(BETA, [1, 99])
    outcomes = {"signed_z (main)": Z, "signed_z_per_sqrt_carriers": Z / np.sqrt(car)[:, None],
                "signed_beta_winsorised": np.clip(BETA, lo, hi)}
    groups = fe.strata(ann, [GENES[i] for i in DIR_ROWS], car[DIR_ROWS])
    print(f"\n[{mask}]", flush=True)
    k = 0
    for name, Y in outcomes.items():
        Mk = M & np.isfinite(Y)
        kinds = [("rows", None), ("within-trait", None)]
        if name.endswith("(main)") or name == "signed_z_per_sqrt_carriers":
            kinds.insert(1, ("stratified", groups))
        for kind, grp in kinds:
            k += 1
            r = test(Y, Mk, S, kind, np.random.default_rng(5300 + k), grp)
            out.append(dict(mask=mask, outcome=name, traits="all", permutation=kind, **r))
            print(f"  {name:28s} {kind:12s} gamma {r['gamma']:+.4f} (95% CI {r['ci_low']:+.4f} to {r['ci_high']:+.4f}) "
                  f"dz {r['dz']:+5.1f} p {r['p']:.4f} pairs {r['n_pairs_with_direction']}", flush=True)
    # adjusted for the synonymous signal of the same gene and trait (linkage disequilibrium with nearby common variants):
    # y = a_g + b_t + gamma * s + kappa * z_syn + e, on pairs with both values (not for the synonymous set itself)
    if mask != "syn":
        Zs = load("syn")[0]
        for traits_label, bmask in [("all", np.ones(len(TRAITS), bool)), ("11 bidirectional", BIDIR)]:
            Ma = M & np.isfinite(Zs) & bmask[None, :]
            Sx = S * bmask[None, :]
            Zs0 = np.where(Ma, Zs, 0.0)
            g, se, wt = fe.fit_adjusted(Z, Sx, Zs0, Ma)
            yt = fe.within(Z, Ma)
            Y_r = yt - wt * (wt * yt).sum() / (wt ** 2).sum()
            for kind in ["rows", "within-trait"]:
                k += 1
                rng = np.random.default_rng(5300 + k)
                perm = np.empty(B)
                for i in range(B):
                    if kind == "within-trait":
                        P = within_trait_perm(Sx, rng)
                    else:
                        P = Sx.copy()
                        P[DIR_ROWS] = Sx[DIR_ROWS[rng.permutation(len(DIR_ROWS))]]
                    perm[i] = fe.gamma_adjusted_given(Y_r, wt, P, Ma)
                r = dict(gamma=g, ci_low=g - 1.96 * se, ci_high=g + 1.96 * se, p_wald=2 * norm.sf(abs(g / se)),
                         perm_mean=perm.mean(), perm_sd=perm.std(),
                         dz=(g - perm.mean()) / perm.std(), p=(1 + (perm >= g).sum()) / (B + 1),
                         n_pairs_with_direction=int(((Sx != 0) & Ma).sum()))
                out.append(dict(mask=mask, outcome="signed_z adjusted for synonymous z", traits=traits_label,
                                permutation=kind, **r))
                print(f"  {'signed_z adj. syn, ' + traits_label:28s} {kind:12s} gamma {g:+.4f} (95% CI {r['ci_low']:+.4f} to "
                      f"{r['ci_high']:+.4f}) dz {r['dz']:+5.1f} p {r['p']:.4f} pairs {r['n_pairs_with_direction']}", flush=True)
    # bidirectional traits only (main outcome)
    Y = outcomes["signed_z (main)"]
    Mb = M & BIDIR[None, :]
    for kind in ["rows", "within-trait"]:
        k += 1
        r = test(Y, Mb, S * BIDIR[None, :], kind, np.random.default_rng(5300 + k))
        out.append(dict(mask=mask, outcome="signed_z (main)", traits="11 bidirectional", permutation=kind, **r))
        print(f"  {'signed_z, 11 bidirectional traits':28s} {kind:12s} gamma {r['gamma']:+.4f} (95% CI {r['ci_low']:+.4f} to "
              f"{r['ci_high']:+.4f}) dz {r['dz']:+5.1f} p {r['p']:.4f} pairs {r['n_pairs_with_direction']}", flush=True)

pd.DataFrame(out).to_csv(config.results("04_direction_test/direction_models.tsv"), sep="\t", index=False, float_format="%.5g")
