"""Datasets S1 and S2 of the PNAS Brief Report.

Brief Reports may not have supplementary figures or tables, only datasets. Dataset S1 therefore collects the tables of
the repository (tables/), all 118 gene-trait pairs with a published patient value (Fig. 1B), both literature readings of
the 96 pairs of the analysis of h beyond height, and the tests added for the Brief Report. Dataset S2 holds the values
shown in Figs. 1 and 2. Dataset S3 is tables/Table_S14_Associations.tsv.gz (too large for a spreadsheet).

Inputs:  tables/*.tsv, data/h_beyond_height/, results of 02_gene_sets, 07_effect_size, 11_supplemental_tables, 04_direction_test,
         figures/brief_report/source_data/ (written by the figure scripts)
Outputs: datasets/Dataset_S1.xlsx, datasets/Dataset_S2.xlsx (in the repository)
"""
import hashlib

import pandas as pd

from rcarriers import config

REPO = config.REPO_DIR
TAB = REPO / "tables"
RES = config.RESULTS_DIR
OUT = REPO / "datasets"
OUT.mkdir(exist_ok=True)
t = lambda n: pd.read_csv(TAB / n, sep="\t")

# ---------- Fig. 1B: all pairs with a published patient value (same rule as figures/brief_report/fig1.py) ----------
A = pd.read_csv(RES / "11_supplemental_tables/association_table.tsv.gz", sep="\t")
A = A[A.variant_class == "pLoF"]
cols = ["symbol", "trait", "patients_n", "sds_patients", "b_het", "carriers_plof", "h", "source", "analysis"]
r1 = (pd.read_csv(RES / "07_effect_size/dominance_coefficient.tsv", sep="\t").rename(columns={"pmid": "source"})
      .assign(analysis="height and literature table"))
h2 = (pd.read_csv(RES / "07_effect_size/h_beyond_height.tsv", sep="\t").query("main_analysis")
      .rename(columns={"source_file": "source"}).assign(analysis="h beyond height (PRAEREG_h2)"))
B = pd.concat([h2[cols], r1[r1.sds_patients.abs() >= .5][cols]], ignore_index=True).drop_duplicates(["symbol", "trait"])
B = B.merge(A[["symbol", "trait", "p", "organ"]], on=["symbol", "trait"]).rename(columns={"p": "p_carriers"})
B["same_direction"] = B.sds_patients * B.b_het > 0
B["shown_in_fig1B"] = False
B.loc[B[B.p_carriers < .05 / len(B)].sort_values("p_carriers").drop_duplicates("symbol").index, "shown_in_fig1B"] = True
assert len(B) == 118 and B.shown_in_fig1B.sum() == 9, (len(B), B.shown_in_fig1B.sum())
B = B.sort_values(["shown_in_fig1B", "p_carriers"], ascending=[False, True])

# ---------- tests added for the Brief Report ----------
reg = t("Table_S3_Test_register.tsv")
H = pd.read_csv(RES / "07_effect_size/h_beyond_height_tests.tsv", sep="\t").iloc[0]
O = pd.read_csv(RES / "07_effect_size/h_beyond_height_by_organ.tsv", sep="\t").iloc[0]
new = [
    ["Brief Report", "Share of UK Biobank participants with a pLoF variant in at least one of 1,561 recessive disease genes on published lists (Fig. 1A)",
     "post hoc (descriptive; gene list chosen after inspection)", "–", "Genebass carrier numbers",
     "75% (all 2,447 genes with pLoF data 87%; Kirk et al. only 58%; severe genes of Fridman et al. only 57%)", "reported"],
    ["Brief Report", "Gene-trait pairs with a patient value and a carrier association at P < 0.05/118 (Fig. 1B)",
     "post hoc (rule defined after inspection)", "–", "Genebass, literature",
     "11 pairs in 9 genes; 7 of 9 genes in the direction of the disease (TFR2, PLOD2 opposite); at P < 0.05, 25 of 29 pairs", "reported"],
    ["Brief Report", "h beyond height, H.1: weighted mean h > 0 (96 pairs selected without looking at carrier effects)",
     "pre-specified (PRAEREG_h2.md)", "PRAEREG_h2.md", "literature, AstraZeneca portal, Genebass",
     f"{int(H.genes)} genes, weighted mean h {H.weighted_mean_h:.3f} (95% CI {H.ci_low:.3f} to {H.ci_high:.3f}), P = {H.p_h1_weighted:.3f}; "
     f"median {H.median_h:.3f}; H.2 (h < 0.5) " + ("P < 0.00002 (no sign flip of 100,000 as extreme)" if H.p_h2_below_half < 1.1e-5
                                                    else f"P = {H.p_h2_below_half:.2g}"), "met"],
    ["Brief Report", "h beyond height, H.3: heterogeneity between organs", "pre-specified (PRAEREG_h2.md)", "PRAEREG_h2.md",
     "literature, AstraZeneca portal, Genebass",
     f"Cochran's Q = {O.cochran_q:.1f}, df = {int(O.df)}, P = {O.p_heterogeneity:.3f}; clear for lipids and blood, about zero for the lung", "reported"],
    ["Brief Report", "h beyond height: deviation from the pre-specification",
     "deviation", "PRAEREG_h2.md", "–",
     "Pairs with a red or yellow flag or discrepant readings were checked against the source text by ⟦WHO⟧ instead of A.Z. as specified; "
     "four rules for cases not covered by the reading instruction were written down after reading, before any carrier effect was computed", "reported"],
]
new = pd.DataFrame(new, columns=[c for c in reg.columns if c != "No."])
new.insert(0, "No.", range(reg["No."].max() + 1, reg["No."].max() + 1 + len(new)))
reg = pd.concat([reg, new], ignore_index=True)

doc = t("Table_S2_Pre_specification_documents.tsv")
sha = hashlib.sha256((REPO / "prespecification/PRAEREG_h2.md").read_bytes()).hexdigest()
doc = pd.concat([doc, pd.DataFrame([["PRAEREG_h2.md", "Dominance coefficient h beyond height", sha, "PRAEREG_h2_EN.md",
                                     "prespecification/PRAEREG_h2.md in the code repository"]], columns=doc.columns)], ignore_index=True)

H2DIR = REPO / "data/h_beyond_height"
sheets = {
    "S1a Genes": (t("Table_S4_Genes.tsv"), "All candidate genes (2,470 included) with gene sets, organ systems and inclusion in each test"),
    "S1b Traits": (t("Table_S5_Traits.tsv"), "All traits with organ system, UK Biobank field and sample size"),
    "S1c HPO direction terms": (t("Table_S8_HPO_terms_with_an_expected_direction.tsv"), "HPO terms that define an expected increase or decrease of a trait"),
    "S1d Published gene lists": (t("Table_S12_Comparison_with_published_gene_lists.tsv"), "Overlap of the gene set with the lists of Kirk et al. and Fridman et al. (Fig. 1A)"),
    "S1e Patient values": (t("Table_S9_Literature_patient_values.tsv"), "Patient values from the literature for height and other traits, with PubMed ID and quotation"),
    "S1f h beyond height, pairs": (pd.read_csv(H2DIR / "selected_pairs.tsv", sep="\t"), "The 96 gene-trait pairs selected for h beyond height, without looking at carrier effects"),
    "S1g h beyond height, reads": (pd.read_csv(H2DIR / "readings.tsv", sep="\t"), "Both literature readings of these pairs with status, source, lines and verbatim quotation"),
    "S1h h beyond height, values": (pd.read_csv(RES / "07_effect_size/h_beyond_height.tsv", sep="\t"), "Released patient values and h for each pair"),
    "S1i Fig1B pairs": (B, "All 118 gene-trait pairs with a published patient value; the pairs shown in Fig. 1B are marked"),
    "S1j Statistical tests": (t("Table_S1_Statistical_tests.tsv"), "Every statistical test with statistic and null model"),
    "S1k Test register": (reg, "All tests with status (pre-specified, exploratory, post hoc, deviation) and result, including failed tests"),
    "S1l Pre-specification": (doc, "Pre-specification documents with SHA-256 checksums"),
    "S1m Sources of bias": (t("Table_S6_Sources_of_bias_and_analyses.tsv"), "Possible sources of bias and the analyses that address them"),
    "S1n Synonymous slopes": (t("Table_S7_Slopes_of_the_synonymous_adjustment.tsv"), "Slopes of the synonymous adjustment per trait"),
}
contents = pd.DataFrame({"sheet": list(sheets), "rows": [len(d) for d, _ in sheets.values()], "content": [c for _, c in sheets.values()]})
with pd.ExcelWriter(OUT / "Dataset_S1.xlsx") as w:
    contents.to_excel(w, sheet_name="Contents", index=False)
    for n, (d, _) in sheets.items():
        d.to_excel(w, sheet_name=n, index=False)

SRC = REPO / "figures/brief_report/source_data"
with pd.ExcelWriter(OUT / "Dataset_S2.xlsx") as w:
    pd.DataFrame({"sheet": ["Fig1B", "Fig2B", "Fig2D"], "content": [
        "Carrier and patient values of the pairs shown in Fig. 1B", "Mean carrier association of genes of both directions in the 11 traits",
        "Direction test in each cohort"]}).to_excel(w, sheet_name="Contents", index=False)
    pd.read_csv(SRC / "fig1B.tsv", sep="\t").to_excel(w, sheet_name="Fig1B", index=False)
    pd.read_csv(RES / "04_direction_test/traits_with_both_directions.tsv", sep="\t").to_excel(w, sheet_name="Fig2B", index=False)
    pd.read_csv(SRC / "fig2D.tsv", sep="\t").to_excel(w, sheet_name="Fig2D", index=False)
print(contents.to_string(index=False))
