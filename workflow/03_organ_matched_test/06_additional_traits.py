"""Trait extension of the revision (stage 22, PRAEREG_revision.md): organ-matched enrichment in 40 new traits; ear and eye.

Pre-specified tests (PRAEREG_revision.md, fixed 2026-12-01 before download; selection in data/revision_trait_selection.tsv):

T22.1 (primary) Organ-matched enrichment in the 40 new continuous traits, pLoF. Model of `03_organ_matched_test/02_enrichment_models.py`,
      z2_gt (capped at 50) = a_g + b_t + delta * x_gt + e_gt, genes assigned to >= 1 of the 11 organs (HPO fraction >= 0.2),
      x_gt = 1 if trait t belongs to an organ of gene g. One-sided permutation P (organ-label sets permuted between genes,
      B = 1000). Success: delta > 0 and P < 0.05. Also: cluster-robust 95% CI and Wald P, stratified permutation (LOEUF decile
      x coding-length quintile x carrier-number quintile), missense, synonymous, each organ separately.
T22.2 (primary) Ear (HP:0000598; ICD-10 H90, H91) and eye (HP:0000478; H35, H54). Signed burden z (|z| <= sqrt(50)) for all
      recessive genes with an organ profile x (4 new + 122 diagnoses of PRAEREG_diagnosen.md), gene and diagnosis fixed
      effects; delta = excess z in (gene of the organ x diagnosis of the organ); one-sided permutation of organ membership
      between genes (B = 10,000). Success per organ: delta > 0 and P < 0.025, pLoF.
T22.3 (secondary) Model of T22.1 across all 31 + 40 traits.

Inputs: data/revision_trait_selection.tsv, Genebass files (`01_download/03_genebass_organ_traits.py`, `01_download/04_genebass_icd10_diagnoses.py`, `01_download/06_genebass_additional_traits.py`), 03_organ_matched_test/organ_fractions_recessive.tsv.gz,
02_gene_sets/gene_annotation.tsv.gz, 02_gene_sets/rare_variant_carriers.tsv, HPO (hp.obo, phenotype.hpoa, genes_to_disease.txt), HGNC.
Outputs: 03_organ_matched_test/additional_traits.tsv, 03_organ_matched_test/additional_traits_per_organ.tsv, 03_organ_matched_test/additional_traits_ear_eye_genes.tsv and the log.
Call: python workflow/03_organ_matched_test/06_additional_traits.py
"""
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import norm

from rcarriers import definitions
from rcarriers import config
from rcarriers import fe_models as fe

REF = config.REF_DIR
SEL = pd.read_csv(config.REVISION_TRAITS, sep="\t")
NEW = SEL[SEL.kind == "continuous"]
NEW_ICD = SEL[SEL.kind == "icd10"]
ORGANS = list(definitions.ORGAN_TRAITS)
OLD_TRAITS = [t for v in definitions.ORGAN_TRAITS.values() for t in v]
T2O = {t: o for o, ts in definitions.ORGAN_TRAITS.items() for t in ts}
T2O.update(dict(zip(NEW.code, NEW.organ)))

annotation = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t").set_index("gene_id")
of = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
members = of[of.frac >= 0.2]
GENES = sorted(set(members.gene_id))
L = np.array([[1.0 if o in s else 0.0 for o in ORGANS]
              for s in [set(members[members.gene_id == g].organ) for g in GENES]])  # gene x organ
rare = pd.read_csv(config.results("02_gene_sets/rare_variant_carriers.tsv"), sep="\t").set_index("gene_id")


def keep_ids(mask):
    return annotation[(annotation[f"keep_{mask}"] == True) & (annotation[f"carriers_{mask}"] >= 10)].index  # noqa: E712


def signed_z(path, ok):
    g = pd.read_csv(path, sep="\t")[["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna().drop_duplicates("gene_id")
    g = g.set_index("gene_id")
    g = g[g.index.isin(ok)]
    return np.sign(g.BETA_Burden) * norm.isf(g.Pvalue_Burden.clip(1e-300) / 2)


def trait_matrix(traits, mask, genes):
    ok = keep_ids(mask)
    Z = pd.DataFrame({t: signed_z(config.GENEBASS_DIR / f"genebass_{t}_{mask}.tsv.gz", ok) for t in traits})
    return Z.reindex(index=genes, columns=traits).values


def wald_p(d, se):
    return 2 * norm.sf(abs(d / se))


def enrichment(traits, mask, B, seed, stratified=False):
    """Model of `03_organ_matched_test/02_enrichment_models.py` on the given traits; returns delta, CI, Wald P, permutation Z and one-sided P."""
    Z = trait_matrix(traits, mask, GENES)
    Y = np.minimum(Z ** 2, 50)
    M = np.isfinite(Y)
    C = np.array([[1.0 if T2O[t] == o else 0.0 for t in traits] for o in ORGANS])
    d, se = fe.fit(Y, (L @ C > 0).astype(float), M)
    Y_t = fe.within(Y, M)
    rng = np.random.default_rng(seed)
    groups = fe.strata(annotation, GENES, rare[f"carriers_final_{mask}"].reindex(GENES).values.astype(float)) \
        if stratified else None
    perm = np.empty(B)
    for i in range(B):
        p = rng.permutation(len(L)) if groups is None else fe.permute_within(len(L), groups, rng)
        perm[i] = fe.delta_given_within_y(Y_t, (L[p] @ C > 0).astype(float), M)
    return dict(delta=d, ci_low=d - 1.96 * se, ci_high=d + 1.96 * se, p_wald=wald_p(d, se),
                z_perm=(d - perm.mean()) / perm.std(), p_perm=(1 + (perm >= d).sum()) / (B + 1),
                n_genes=int((M.sum(1) > 0).sum()), n_traits=len(traits), n_pairs=int(M.sum()), B=B), (Y, M, C)


rows, organ_rows = [], []
new_traits = list(NEW.code)
print(f"T22.1 new continuous traits: {len(new_traits)}; genes assigned to >= 1 of 11 organs: {len(GENES)}", flush=True)
for k, mask in enumerate(["plof", "mislc", "syn"]):
    for stratified in [False, True]:
        r, (Y, M, C) = enrichment(new_traits, mask, 1000, 5510 + 10 * k + stratified, stratified)
        perm_label = "stratified LOEUF x CDS x carriers" if stratified else "free"
        rows.append(dict(test="T22.1 new traits", mask=mask, permutation=perm_label, **r))
        print(f"  [{mask}] {perm_label:34s} delta {r['delta']:+.4f} (95% CI {r['ci_low']:+.4f} to {r['ci_high']:+.4f}; "
              f"Wald P {r['p_wald']:.2g}) Z_perm {r['z_perm']:+.1f} P_perm {r['p_perm']:.4f} "
              f"genes {r['n_genes']} pairs {r['n_pairs']}", flush=True)
    if mask == "syn":
        continue
    # each organ separately (descriptive): x = gene in organ o and trait of organ o, new traits only
    Y_t = fe.within(Y, M)
    for j, o in enumerate(ORGANS):
        X = np.outer(L[:, j], C[j])
        if C[j].sum() == 0:
            continue
        d, se = fe.fit(Y, X, M)
        rng = np.random.default_rng(5600 + j)
        perm = np.array([fe.delta_given_within_y(Y_t, np.outer(L[rng.permutation(len(L)), j], C[j]), M) for _ in range(1000)])
        organ_rows.append(dict(mask=mask, organ=o, n_new_traits=int(C[j].sum()), n_genes_in_organ=int(L[:, j].sum()),
                               delta=d, ci_low=d - 1.96 * se, ci_high=d + 1.96 * se, z_perm=(d - perm.mean()) / perm.std(),
                               p_perm=(1 + (perm >= d).sum()) / 1001))
    R = pd.DataFrame([r for r in organ_rows if r["mask"] == mask]).sort_values("z_perm", ascending=False)
    print(f"  [{mask}] per organ (new traits): " + " | ".join(f"{r.organ} ({r.n_new_traits}) {r.z_perm:+.1f}"
                                                         for r in R.itertuples()), flush=True)

print("\nT22.3 all 31 + 40 traits (secondary)", flush=True)
for k, mask in enumerate(["plof", "mislc", "syn"]):
    r, _ = enrichment(OLD_TRAITS + new_traits, mask, 1000, 5530 + k)
    rows.append(dict(test="T22.3 all traits", mask=mask, permutation="free", **r))
    print(f"  [{mask}] delta {r['delta']:+.4f} (95% CI {r['ci_low']:+.4f} to {r['ci_high']:+.4f}; Wald P {r['p_wald']:.2g}) "
          f"Z_perm {r['z_perm']:+.1f} P_perm {r['p_perm']:.4f} traits {r['n_traits']} pairs {r['n_pairs']}", flush=True)

# ---- T22.2 ear and eye ------------------------------------------------------------------------------------------------
# Organ fraction for the two new organs, computed exactly as in `03_organ_matched_test/01_gene_trait_matrix.py` (fraction of the HPO terms of all OMIM diseases
# of the gene that lie in the subtree; genes with >= 3 terms; same recessive gene set).
children = defaultdict(set)
current = None
for line in open(REF / "hp.obo", encoding="utf-8"):
    if line.startswith("id: HP:"):
        current = line.split()[1]
    elif line.startswith("is_a:") and current:
        children[line.split()[1]].add(current)


def descendants(root):
    out, stack = {root}, [root]
    while stack:
        for c in children[stack.pop()]:
            if c not in out:
                out.add(c)
                stack.append(c)
    return out


SUB = {"ear": descendants("HP:0000598"), "eye": descendants("HP:0000478")}
hpoa = pd.read_csv(REF / "phenotype.hpoa", sep="\t", comment="#", dtype=str)
hpoa = hpoa[hpoa.database_id.str.startswith("OMIM") & (hpoa.aspect == "P") & (hpoa.qualifier != "NOT")]
hgnc = pd.read_csv(REF / "hgnc.txt", sep="\t", dtype=str, usecols=["entrez_id", "ensembl_gene_id"]).dropna()
entrez2ensembl = dict(zip(hgnc.entrez_id, hgnc.ensembl_gene_id))
g2d = pd.read_csv(REF / "genes_to_disease.txt", sep="\t", dtype=str)
g2d = g2d[g2d.association_type == "MENDELIAN"]
g2d["gene_id"] = g2d.ncbi_gene_id.str.replace("NCBIGene:", "").map(entrez2ensembl)
disease_terms = hpoa.groupby("database_id").hpo_id.apply(set)
gene_terms = (g2d.dropna(subset=["gene_id"]).groupby("gene_id").disease_id
              .apply(lambda ds: set().union(*[disease_terms.get(d, set()) for d in ds])))
UNIVERSE = sorted(set(of.gene_id))          # all recessive genes with an organ profile (>= 3 HPO terms)
mem = []
for g in UNIVERSE:
    t = gene_terms.get(g, set())
    mem.append(dict(gene_id=g, n_terms=len(t), **{f"frac_{o}": len(t & s) / len(t) if t else np.nan for o, s in SUB.items()}))
MEM = pd.DataFrame(mem)
for o in SUB:
    MEM[o] = MEM[f"frac_{o}"] >= 0.2
MEM.to_csv(config.results("03_organ_matched_test/additional_traits_ear_eye_genes.tsv"), sep="\t", index=False, float_format="%.4g")
assert (MEM.n_terms >= 3).all(), "universe must match `03_organ_matched_test/01_gene_trait_matrix.py`"
print(f"\nT22.2 universe: {len(UNIVERSE)} genes; ear {int(MEM.ear.sum())}, eye {int(MEM.eye.sum())}", flush=True)

ICD_OLD = pd.read_csv(config.ICD10_SELECTION, sep="\t")
CODES = list(ICD_OLD.icd) + list(NEW_ICD.code)
C2O = dict(zip(NEW_ICD.code, NEW_ICD.organ))
for mask in ["plof", "mislc", "syn"]:
    ok = keep_ids(mask)
    Z = pd.DataFrame({c: signed_z(config.GENEBASS_ICD_DIR / f"{c}_{mask}.tsv.gz", ok) for c in CODES})
    Z = Z.reindex(index=UNIVERSE, columns=CODES).clip(-np.sqrt(50), np.sqrt(50))
    Y = Z.values
    M = np.isfinite(Y)
    Y_t = fe.within(Y, M)
    for j, o in enumerate(["ear", "eye"]):
        g_in = MEM.set_index("gene_id").reindex(UNIVERSE)[o].values.astype(float)
        c_in = np.array([1.0 if C2O.get(c) == o else 0.0 for c in CODES])
        d, se = fe.fit(Y, np.outer(g_in, c_in), M)
        B = 10000
        rng = np.random.default_rng(5700 + 10 * j + ["plof", "mislc", "syn"].index(mask))
        perm = np.array([fe.delta_given_within_y(Y_t, np.outer(g_in[rng.permutation(len(g_in))], c_in), M)
                         for _ in range(B)])
        n_g = int(((g_in > 0) & (M[:, c_in > 0].any(1))).sum())
        r = dict(test=f"T22.2 {o}", mask=mask, permutation="free", delta=d, ci_low=d - 1.96 * se, ci_high=d + 1.96 * se,
                 p_wald=wald_p(d, se), z_perm=(d - perm.mean()) / perm.std(), p_perm=(1 + (perm >= d).sum()) / (B + 1),
                 n_genes=int((M.sum(1) > 0).sum()), n_genes_in_organ=n_g, n_traits=int(c_in.sum()), n_pairs=int(M.sum()), B=B)
        rows.append(r)
        print(f"  [{mask}] {o}: genes in organ with data {n_g}; delta {d:+.4f} (95% CI {r['ci_low']:+.4f} to "
              f"{r['ci_high']:+.4f}; Wald P {r['p_wald']:.2g}) Z_perm {r['z_perm']:+.1f} P_perm {r['p_perm']:.4f}", flush=True)
        if mask == "plof":
            # strongest gene-diagnosis pairs of the organ (descriptive)
            sub = Z.loc[g_in > 0, [c for c in CODES if C2O.get(c) == o]]
            top = sub.stack().sort_values(ascending=False).head(5)
            sym = annotation.reindex([g for g, _ in top.index]).get("symbol", pd.Series(dtype=str))
            print("      strongest: " + ", ".join(f"{s if isinstance(s, str) else g} {c} z {v:+.1f}"
                                                  for (g, c), v, s in zip(top.index, top.values, sym.values)), flush=True)

pd.DataFrame(rows).to_csv(config.results("03_organ_matched_test/additional_traits.tsv"), sep="\t", index=False, float_format="%.5g")
pd.DataFrame(organ_rows).to_csv(config.results("03_organ_matched_test/additional_traits_per_organ.tsv"), sep="\t", index=False,
                                float_format="%.5g")
print("\nSuccess criteria: T22.1 pLoF delta > 0 and P_perm < 0.05; T22.2 per organ pLoF delta > 0 and P_perm < 0.025", flush=True)
