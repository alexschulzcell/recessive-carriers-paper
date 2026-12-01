"""Gene-level statistics of all replication cohorts in one long table.

Added for the AJHG revision (audit A2: no replication value at gene level was in any supplementary table).
Rows: genes of the master gene table (`11_supplemental_tables/03_gene_table.py`) x cohort x trait. Columns:
  cohort (GH_burden = Genes & Health gene-burden results; GH, FMS, CHIP, FG, BBJ = variant-level data aggregated per gene
  by replication_tests.py), trait, z_plof and z_coding (signed: Stouffer sum over the gene's variants, oriented to the
  loss-of-function allele for pLoF; for GH_burden z = BETA/SE of the REGENIE burden test, masks A = pLoF and C = pLoF +
  missense), z2_plof and z2_coding (undirected statistic, chi-square sum converted to z^2; variant-level cohorts only).
Inputs: the gene-statistic caches written by `05_replication/01_independent_cohorts.py`, `05_replication/04_direction_variant_level.py` and `05_replication/07_finngen_biobank_japan.py` (RC_RESULTS_DIR/cache/replication_*), the Genes &
Health REGENIE burden files (config.GH_BURDEN_DIR), 11_supplemental_tables/gene_table.tsv (`11_supplemental_tables/03_gene_table.py`).
Output: 11_supplemental_tables/replication_gene_table.tsv.gz (in RC_RESULTS_DIR).
Call: python workflow/11_supplemental_tables/05_replication_gene_table.py
"""
import re

import pandas as pd

from rcarriers import config

G = pd.read_csv(config.results("11_supplemental_tables") / "gene_table.tsv", sep="\t")[["gene_id", "symbol"]]
genes = set(G.gene_id)
cache = config.CACHE_DIR
parts = []
for signed_dir, undirected_dir in [("replication_signed_gene_stats", "replication_gene_stats"),
                                   ("replication_signed_gene_stats_fg", "replication_gene_stats_fg"),
                                   ("replication_signed_gene_stats_bbj", "replication_gene_stats_bbj")]:
    for f in sorted((cache / signed_dir).glob("*.tsv.gz")):
        cohort, trait = f.name.replace(".tsv.gz", "").split("_", 1)
        s = pd.read_csv(f, sep="\t", index_col=0).rename(columns={"plof": "z_plof", "coding": "z_coding"})
        u_file = cache / undirected_dir / f.name
        if u_file.exists():
            u = pd.read_csv(u_file, sep="\t", index_col=0).rename(columns={"plof": "z2_plof", "coding": "z2_coding"})
            s = s.join(u, how="outer")
        s = s[s.index.isin(genes)]
        parts.append(s.reset_index().rename(columns={s.index.name or "index": "gene_id"}).assign(cohort=cohort, trait=trait))

# Genes & Health gene-burden (REGENIE), as read in `05_replication/02_genes_and_health_burden.py`/`08_cell_type_specificity/05_specificity_and_direction_genes_and_health.py`
GH_TRAITS = {"Height": "height", "Hb": "hb", "MCV": "mcv", "RBC": "rbc", "Platelets": "plt", "WBC": "wbc",
             "Lymphocytes": "lymph", "creatinine": "creat", "Urate": "urate", "Urea": "urea", "Phosphate": "phosphate",
             "ALT": "alt", "AST": "ast", "GGT": "ggt", "Bilirubin": "bili", "Albumin": "albumin", "LDL-C": "ldl",
             "HDL-C": "hdl", "Triglycerides": "tg", "Total_cholesterol": "chol", "Glucose_non_fasting": "glucose",
             "HbA1c": "hba1c", "FEV1": "fev1", "Systolic_BP": "sbp"}
for f in sorted(config.GH_BURDEN_DIR.glob("*_genetests_*.regenie.gz")):
    mt = re.search(r"2024_05_08_(.+?)\.residual_GNH", f.name)
    if not mt or mt.group(1) not in GH_TRAITS:
        continue
    d = pd.read_csv(f, sep=" ", comment="#", usecols=["ID", "A1FREQ", "N", "TEST", "BETA", "SE"])
    d = d[d.TEST == "ADD"]
    d["gene_id"] = d.ID.str.extract(r"\((ENSG\d+)\)")[0]
    d["mask"] = d.ID.str.extract(r"\)\.(MASK_.+)$")[0]
    d = d[(d.A1FREQ * 2 * d.N >= 5) & d.SE.gt(0) & d.gene_id.isin(genes)]
    d["z"] = d.BETA / d.SE
    w = d.pivot_table(index="gene_id", columns="mask", values="z", aggfunc="first")
    x = pd.DataFrame({"z_plof": w.get("MASK_A.0.01"), "z_coding": w.get("MASK_C.0.01")}).reset_index()
    parts.append(x.assign(cohort="GH_burden", trait=GH_TRAITS[mt.group(1)]))

R = pd.concat(parts, ignore_index=True).merge(G, on="gene_id", how="left")
R = R[["gene_id", "symbol", "cohort", "trait", "z_plof", "z_coding", "z2_plof", "z2_coding"]].sort_values(
    ["symbol", "cohort", "trait"])
R.to_csv(config.results("11_supplemental_tables") / "replication_gene_table.tsv.gz", sep="\t", index=False, float_format="%.5g")
print(f"Replication gene table: {len(R)} rows; cohorts {R.cohort.value_counts().to_dict()}")
