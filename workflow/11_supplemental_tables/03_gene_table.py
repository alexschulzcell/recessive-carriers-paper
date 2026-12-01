"""Master gene table: every gene that enters any analysis, with all assignments and the reason it is or is not analysed.

Added for the AJHG revision (reviewer 2, points 3, 4, 21, 25-27: the list of the 2,470 recessive genes, the size of each
gene set before and after filtering, and genes shown in figures were not findable in the supplementary tables).
One row per gene. Columns:
  identity: gene_id, symbol
  gene sets: gene_set (`02_gene_sets/02_gene_annotation.py`), nosology_class and nosology_groups (2023 Nosology), recessive_universe (purely
    recessive by HPO or recessive skeletal dysplasia gene, protein-coding), added_through_nosology (recessive dysplasia
    gene that is not purely recessive by HPO), gh_igf_axis_reference (reference genes of the IGF-1 panel of the skeletal figure), matrix_candidate
    (`10_skeletal_example/08_new_dysplasia_genes.py`)
  HPO/OMIM: hpo_ar, hpo_ad, hpo_xl, n_omim_diseases, organ fractions per organ (frac_<organ>), assigned_organs
    (fraction >= 0.2), in_test1 (>= 1 organ), n_direction_pairs and direction_traits (test 2), in_test2
  constraint and annotation: loeuf, cds_length, s_het (GeneBayes posterior mean), go_class (MATRIX / LYSO / CILIUM /
    other), enzyme
  carriers (`02_gene_sets/03_rare_variant_carriers.py`): carriers_<set>, carrier_source_<set>, homozygotes_<set>, n_common_variants_<set>
  analysis flags: genebass_qc_<set> (Genebass gene QC passed), analysed_<set> (QC passed and >= 10 carriers by the
    gene-QC count, exactly as in the analyses),
    not_analysed_reason_<set>
Gene x organ memberships of the cell-type analyses (W1, W2b, W4) are in a second table (gene_organ_units.tsv).

Inputs: 02_gene_sets/gene_annotation.tsv.gz, 03_organ_matched_test/organ_fractions_recessive.tsv.gz, direction map (31), 10_skeletal_example/shet_merged.tsv.gz,
10_skeletal_example/go_classes.tsv, 10_skeletal_example/enzyme_genes.tsv, 10_skeletal_example/new_dysplasia_gene_candidates.tsv, 02_gene_sets/rare_variant_carriers.tsv,
08_cell_type_specificity/main_product_units_<set>.tsv and main_product_cell_type_units_<set>.tsv.
Outputs: 11_supplemental_tables/gene_table.tsv, 11_supplemental_tables/gene_organ_units.tsv (in RC_RESULTS_DIR).
Call: python workflow/11_supplemental_tables/03_gene_table.py
"""
import numpy as np
import pandas as pd

from rcarriers import definitions
from rcarriers import config
from rcarriers.direction_map import build_direction_map

GH_IGF_AXIS = ["IGF1R", "PAPPA", "IRS1", "GHSR", "GHRH", "IGF2BP2", "IGFALS", "GHR", "STAT5B", "PAPPA2", "IGF1"]
OUT = config.results("11_supplemental_tables")
OUT.mkdir(exist_ok=True)

A = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t")
of = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
shet = pd.read_csv(config.results("10_skeletal_example/shet_merged.tsv.gz"), sep="\t")[["gene_id", "post_mean"]]
go = pd.read_csv(config.results("10_skeletal_example/go_classes.tsv"), sep="\t")[["gene_id", "category"]]
enz = pd.read_csv(config.results("10_skeletal_example/enzyme_genes.tsv"), sep="\t")
cand = pd.read_csv(config.results("10_skeletal_example/new_dysplasia_gene_candidates.tsv"), sep="\t")
rare = pd.read_csv(config.results("02_gene_sets/rare_variant_carriers.tsv"), sep="\t")
dm = build_direction_map()

pure = A.protein_coding & (A.hpo_ar == 1) & (A.hpo_ad != 1) & (A.hpo_xl != 1)
A["recessive_universe"] = A.protein_coding & (pure | (A.set == "AR_nos"))
A["added_through_nosology"] = (A.set == "AR_nos") & ~pure
A["gh_igf_axis_reference"] = A.symbol.isin(GH_IGF_AXIS)
A["matrix_candidate"] = A.symbol.isin(set(cand.symbol))

frac = of.pivot(index="gene_id", columns="organ", values="frac")
frac = frac[definitions.sort_organs(frac.columns)].add_prefix("frac_")
assigned = of[of.frac >= 0.2].groupby("gene_id").organ.apply(lambda s: ";".join(definitions.sort_organs(s)))
dir_pairs = {g: r for g, r in dm.directions.items()}

keep = set(A[A.recessive_universe | A.nos_class.notna() | A.gh_igf_axis_reference | A.matrix_candidate].gene_id)
G = A[A.gene_id.isin(keep)].copy()
G = G.merge(frac, left_on="gene_id", right_index=True, how="left")
G["has_organ_profile"] = G.gene_id.isin(set(of.gene_id))
G["assigned_organs"] = G.gene_id.map(assigned)
G["in_test1"] = G.assigned_organs.notna()
G["n_direction_pairs"] = G.gene_id.map(lambda g: len(dir_pairs.get(g, {})))
G["direction_traits"] = G.gene_id.map(lambda g: ";".join(f"{t}{'+' if s > 0 else '-'}" for t, s in sorted(dir_pairs[g].items()))
                                      if g in dir_pairs else np.nan)
G["in_test2"] = G.n_direction_pairs > 0
G = G.merge(shet, on="gene_id", how="left").merge(go, on="gene_id", how="left").merge(enz, on="gene_id", how="left")

cols = ["gene_id"]
for s in ["plof", "mislc", "syn"]:
    cols += [f"carriers_final_{s}", f"carrier_source_{s}", f"homozygotes_{s}", f"n_common_variants_{s}"]
G = G.merge(rare[cols], on="gene_id", how="left")
for s, label in [("plof", "plof"), ("mislc", "missense"), ("syn", "synonymous")]:
    G[f"genebass_qc_{label}"] = G[f"keep_{s}"] == True  # noqa: E712
    # analysed exactly as in the analyses: Genebass QC passed and >= 10 carriers by the gene-QC count (`02_gene_sets/02_gene_annotation.py`);
    # carriers_<set> is the corrected rare-variant count of `02_gene_sets/03_rare_variant_carriers.py` (differs only for genes with common variants)
    G[f"analysed_{label}"] = G[f"genebass_qc_{label}"] & (G[f"carriers_{s}"] >= 10)
    G[f"not_analysed_reason_{label}"] = np.select(
        [G[f"keep_{s}"].isna(), ~G[f"genebass_qc_{label}"], G[f"carriers_{s}"] < 10],
        ["not in Genebass", "Genebass gene QC failed", "< 10 carriers"], "")
    G[f"carriers_{label}"] = G[f"carriers_final_{s}"].fillna(G[f"carriers_{s}"])

T = G.rename(columns={"set": "gene_set", "nos_class": "nosology_class", "nos_groups": "nosology_groups",
                      "hpo_n_dis": "n_omim_diseases", "oe_lof_upper": "loeuf", "post_mean": "s_het",
                      "category": "go_class"})
first = ["gene_id", "symbol", "gene_set", "recessive_universe", "added_through_nosology", "nosology_class",
         "nosology_groups", "gh_igf_axis_reference", "matrix_candidate", "hpo_ar", "hpo_ad", "hpo_xl", "n_omim_diseases",
         "has_organ_profile", "assigned_organs", "in_test1", "n_direction_pairs", "direction_traits", "in_test2",
         "loeuf", "cds_length", "s_het", "go_class", "enzyme"]
rest = [c for c in T.columns if c.startswith("frac_")]
rest += [f"{k}_{lab}" for lab in ["plof", "missense", "synonymous"]
         for k in ["carriers", "genebass_qc", "analysed", "not_analysed_reason"]]
rest += [c for c in T.columns if c.startswith(("carrier_source_", "homozygotes_", "n_common_variants_"))]
T = T[first + rest].sort_values("symbol")
T.to_csv(OUT / "gene_table.tsv", sep="\t", index=False, float_format="%.5g")

# gene x organ units of the cell-type analyses (one row per gene x organ, pLoF values; membership is mask-independent)
U = pd.read_csv(config.results("08_cell_type_specificity/main_product_cell_type_units_plof.tsv"), sep="\t")[["gene_id", "organ", "cell_specificity", "W4"]]
V = pd.read_csv(config.results("08_cell_type_specificity/main_product_units_plof.tsv"), sep="\t")[
    ["gene_id", "symbol", "organ", "W1", "expr", "specificity", "W2a", "W2b", "W3", "value"]]
V = V.merge(U, on=["gene_id", "organ"], how="left").rename(columns={"value": "value_plof"})
Vm = pd.read_csv(config.results("08_cell_type_specificity/main_product_units_mislc.tsv"), sep="\t")[["gene_id", "organ", "value"]]
V = V.merge(Vm.rename(columns={"value": "value_missense"}), on=["gene_id", "organ"], how="outer")
V.sort_values(["organ", "symbol"]).to_csv(OUT / "gene_organ_units.tsv", sep="\t", index=False, float_format="%.5g")

print(f"Gene table: {len(T)} genes")
print(f"  recessive universe {int(T.recessive_universe.sum())}; with organ profile {int(T.has_organ_profile.sum())}; "
      f"test 1 {int(T.in_test1.sum())}; test 2 {int(T.in_test2.sum())}; added through the nosology "
      f"{int(T.added_through_nosology.sum())}")
for lab in ["plof", "missense", "synonymous"]:
    r = T[T.in_test1][f"not_analysed_reason_{lab}"].value_counts().to_dict()
    print(f"  test-1 genes, {lab}: analysed {int(T[T.in_test1][f'analysed_{lab}'].sum())}; not analysed: {r}")
print(f"Gene x organ units: {len(V)} rows")
