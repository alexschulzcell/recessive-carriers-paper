"""Comparison of our recessive gene set with two published autosomal recessive gene lists (reviewer 2, point 5).

Added for the AJHG revision. Lists (supplementary tables, downloaded by hand into config.REF_DIR / gene_lists):
  Kirk et al. 2021, Eur J Hum Genet 29:79-87 (Mackenzie's Mission): Table S4, 1,300 genes selected for reproductive
    carrier screening (autosomal recessive and X-linked, severe childhood-onset conditions); Table S2, 2,397 genes assessed.
  Fridman et al. 2021, Am J Hum Genet 108:608-619: Table S1, 1,929 autosomal recessive disease genes analysed, with a flag
    for severe phenotypes.
Symbols are mapped to Ensembl ids via HGNC (approved, previous and alias symbols; unique matches only).
Outputs:
  overlap of each list with our recessive universe (2,470 genes), test-1 genes (organ assigned) and test-2 genes
  (direction), and for list genes missing from our universe the reason (not in Genebass / not protein-coding / dominant or
  X-linked OMIM disease in HPO / fewer than three HPO terms / no OMIM disease in HPO);
  tests 1 and 2 (models of `03_organ_matched_test/02_enrichment_models.py` and `04_direction_test/04_direction_models.py`, main outcome, free permutation, B = 1000) restricted to the genes on each list.
Files: 02_gene_sets/published_gene_lists.tsv (per gene), 02_gene_sets/published_gene_lists_tests.tsv, and the log.
Call: python workflow/02_gene_sets/04_published_gene_lists.py
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import norm

from rcarriers import definitions
from rcarriers import config
from rcarriers import fe_models as fe
from rcarriers.direction_map import build_direction_map

B = 1000
GL = config.REF_DIR / "gene_lists"
h = pd.read_csv(config.REF_DIR / "hgnc.txt", sep="\t", dtype=str, usecols=["symbol", "alias_symbol", "prev_symbol",
                                                                           "ensembl_gene_id"]).dropna(subset=["ensembl_gene_id"])
sym2ens, alt = dict(zip(h.symbol, h.ensembl_gene_id)), defaultdict(set)
for r in h.itertuples():
    for col in (r.alias_symbol, r.prev_symbol):
        if isinstance(col, str):
            for a in col.split("|"):
                alt[a].add(r.ensembl_gene_id)


def ens(s):
    s = str(s).strip()
    if s in sym2ens:
        return sym2ens[s]
    a = alt.get(s, set())
    return next(iter(a)) if len(a) == 1 else None


def read_list(path, header_row, col):
    d = pd.read_excel(path, header=header_row)
    return d[col].dropna().astype(str).str.strip().tolist(), d


kirk, _ = read_list(GL / "kirk2021" / "41431_2020_685_MOESM5_ESM.xlsx", 1, "Gene Name")
kirk_assessed, ka = read_list(GL / "kirk2021" / "41431_2020_685_MOESM3_ESM.xlsx", 1, "Gene")
fridman, fd = read_list(GL / "fridman2021" / "mmc2.xlsx", 1, "Gene")
sev_col = [c for c in fd.columns if str(c).startswith("Severe")][0]
fridman_severe = fd[fd[sev_col].astype(str).str.strip() == "V"]["Gene"].astype(str).str.strip().tolist()
LISTS = {"Kirk2021_screening_1300": kirk, "Fridman2021_AR_1929": fridman, "Fridman2021_severe": fridman_severe}

A = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t")
Ai = A.set_index("gene_id")
of = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
universe = set(of.gene_id)
test1 = set(of[of.frac >= 0.2].gene_id)
dm = build_direction_map()
test2 = set(dm.genes)
pure = A.protein_coding & (A.hpo_ar == 1) & (A.hpo_ad != 1) & (A.hpo_xl != 1)
rec_any = set(A[pure | (A.set == "AR_nos")].gene_id)


def reason(g):
    if g is None:
        return "symbol not mapped to Ensembl"
    if g not in Ai.index:
        return "not in Genebass"
    r = Ai.loc[g]
    if not r.protein_coding:
        return "not protein-coding"
    if pd.isna(r.hpo_n_dis):
        return "no OMIM disease in HPO"
    if r.hpo_ad == 1 or r.hpo_xl == 1:
        return "also dominant or X-linked OMIM disease (HPO)"
    if r.hpo_ar != 1:
        return "no autosomal recessive OMIM disease (HPO)"
    if g in rec_any and g not in universe:
        return "fewer than 3 HPO phenotype terms"
    return "other"


rows, summary = [], []
for name, syms in LISTS.items():
    ids = [ens(s) for s in syms]
    mapped = {g for g in ids if g}
    for s, g in zip(syms, ids):
        rows.append(dict(list=name, symbol_in_list=s, gene_id=g, in_universe=g in universe, in_test1=g in test1,
                         in_test2=g in test2, reason_not_in_universe="" if g in universe else reason(g)))
    R = pd.DataFrame([r for r in rows if r["list"] == name])
    summary.append(dict(list=name, n_list=len(syms), mapped=len(mapped), in_universe=len(mapped & universe),
                        in_test1=len(mapped & test1), in_test2=len(mapped & test2),
                        universe_genes_not_on_list=len(universe - mapped)))
    print(f"\n{name}: {len(syms)} genes, mapped {len(mapped)}; in our recessive universe {len(mapped & universe)} "
          f"({len(mapped & universe) / len(mapped):.0%}); test 1 {len(mapped & test1)}; test 2 {len(mapped & test2)}; "
          f"our universe genes not on the list: {len(universe - mapped)}")
    print("  list genes not in our universe, by reason:",
          R[~R.in_universe].reason_not_in_universe.value_counts().to_dict())
G = pd.DataFrame(rows)
G.to_csv(config.results("02_gene_sets/published_gene_lists.tsv"), sep="\t", index=False)

# --- tests 1 and 2 restricted to the genes of each list
ORGANS = list(definitions.ORGAN_TRAITS)
TRAITS1 = [t for v in definitions.ORGAN_TRAITS.values() for t in v]
T2O = {t: o for o, ts in definitions.ORGAN_TRAITS.items() for t in ts}
C = np.array([[1.0 if T2O[t] == o else 0.0 for t in TRAITS1] for o in ORGANS])
members = of[of.frac >= 0.2]
GENES1 = sorted(test1)
L = np.array([[1.0 if o in s else 0.0 for o in ORGANS] for s in [set(members[members.gene_id == g].organ) for g in GENES1]])


def zmat(genes, traits, mask, cap=True):
    ok = Ai[(Ai[f"keep_{mask}"] == True) & (Ai[f"carriers_{mask}"] >= 10)].index  # noqa: E712
    z = {}
    for t in traits:
        g = pd.read_csv(config.GENEBASS_DIR / f"genebass_{t}_{mask}.tsv.gz", sep="\t")[
            ["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna().drop_duplicates("gene_id").set_index("gene_id")
        g = g[g.index.isin(ok)]
        zz = norm.isf(g.Pvalue_Burden.clip(1e-300) / 2)
        z[t] = np.sign(g.BETA_Burden) * (np.minimum(zz, np.sqrt(50)) if cap else zz)
    return pd.DataFrame(z).reindex(index=genes, columns=traits).values


tests = []
for mask in ["plof", "mislc"]:
    Z1 = zmat(GENES1, TRAITS1, mask)
    Y1 = Z1 ** 2
    GENES2 = sorted(dm.recessive_genes)
    Z2 = zmat(GENES2, dm.traits, mask)
    S = np.zeros((len(GENES2), len(dm.traits)))
    gi = {g: i for i, g in enumerate(GENES2)}
    for g, row in zip(dm.genes, dm.S):
        S[gi[g]] = row
    for k, (name, syms) in enumerate(LISTS.items()):
        on = {ens(s) for s in syms} - {None}
        rng = np.random.default_rng(5900 + k)
        # test 1 on list genes
        r1 = np.array([g in on for g in GENES1])
        Yr, Mr, Lr = Y1[r1], np.isfinite(Y1[r1]), L[r1]
        d, se = fe.fit(Yr, (Lr @ C > 0).astype(float), Mr)
        Yt = fe.within(Yr, Mr)
        perm = np.array([fe.delta_given_within_y(Yt, (Lr[rng.permutation(len(Lr))] @ C > 0).astype(float), Mr)
                         for _ in range(B)])
        tests.append(dict(mask=mask, list=name, test="1 organ enrichment", n_genes=int(r1.sum()), estimate=d,
                          ci_low=d - 1.96 * se, ci_high=d + 1.96 * se, z_perm=(d - perm.mean()) / perm.std(),
                          p=(1 + (perm >= d).sum()) / (B + 1)))
        # test 2 on list genes (all recessive genes of the list; direction rows permuted among list genes with a direction)
        r2 = np.array([g in on for g in GENES2])
        Zr, Sr = Z2[r2], S[r2]
        Mr = np.isfinite(Zr)
        dr = np.where(np.abs(Sr).sum(1) > 0)[0]
        g_, se = fe.fit(Zr, Sr, Mr)
        Yt = fe.within(Zr, Mr)
        perm = np.empty(B)
        for i in range(B):
            P = Sr.copy()
            P[dr] = Sr[dr[rng.permutation(len(dr))]]
            perm[i] = fe.delta_given_within_y(Yt, P, Mr)
        tests.append(dict(mask=mask, list=name, test="2 direction", n_genes=int(len(dr)), estimate=g_,
                          ci_low=g_ - 1.96 * se, ci_high=g_ + 1.96 * se, z_perm=(g_ - perm.mean()) / perm.std(),
                          p=(1 + (perm >= g_).sum()) / (B + 1)))
Tt = pd.DataFrame(tests)
Tt.to_csv(config.results("02_gene_sets/published_gene_lists_tests.tsv"), sep="\t", index=False, float_format="%.5g")
print("\nTests restricted to the genes of each list (main outcome, free permutation):")
print(Tt.round(4).to_string(index=False))
