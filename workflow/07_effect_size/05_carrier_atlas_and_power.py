"""Carrier atlas: expected direction, observed association and detectable effect for every gene x trait pair.

For every gene x trait pair of the gene-specific HPO direction map (direction_map.py, unchanged from `04_direction_test/03_direction_by_gene.py`):
expected direction, observed signed z (UK Biobank pLoF / missense / synonymous), number of carriers, minimal detectable
effect (MDE, 80 % power, alpha 0.05), organ specificity (tissue, as in `08_cell_type_specificity/01_main_product_genes.py`), and a status: confirmed / opposite /
silent but measurable / not yet measurable (TET2 pairs are excluded because of clonal haematopoiesis).
Prospective part: for the open pairs, the predicted direction and the cohort size from which a uniform effect of
0.043 SD (median carrier effect on height, 0.40 cm / 9.3 cm) becomes detectable with 80 % power. The prediction that was
recorded on October 20, 2026 is prespecification/recorded_prediction/ATLAS_VORHERSAGE_2026-10-20.tsv (unchanged). With the argument --freeze
the script writes a new dated prediction file (07_effect_size/carrier_atlas_prediction_<date>.tsv; an existing file is never overwritten);
without it, it writes the open pairs to 07_effect_size/carrier_atlas_open_pairs.tsv.
Carrier numbers (revision): pLoF carriers from rare variants (`02_gene_sets/03_rare_variant_carriers.py`, carriers_final_plof) when available, because the
Genebass gene-QC carrier frequency includes common variants for 124 genes; otherwise N * (1 - exp(-2 * CAF)) from the gene QC.

Inputs: direction map (HPO, Genebass, gene annotation), HPA tissue consensus (reference folder, hpa_tissue.zip).
Outputs: 07_effect_size/carrier_atlas.tsv and 07_effect_size/carrier_atlas_open_pairs.tsv (with --freeze: 07_effect_size/carrier_atlas_prediction_<today>.tsv).
Call: python workflow/07_effect_size/05_carrier_atlas_and_power.py [--freeze]
"""
import datetime
import hashlib
import sys
import zipfile

import numpy as np
import pandas as pd

from rcarriers import definitions
from rcarriers import config
from rcarriers import direction_map

dm = direction_map.build_direction_map()
GENES, Smat, TRAITS, RAW, annotation = dm.genes, dm.S, dm.traits, dm.raw, dm.annotation

TRAIT_TO_ORGAN = {t: o for o, v in definitions.ORGAN_TRAITS.items() for t in v}
TISSUES = {"blood": ["bone marrow"], "immune": ["bone marrow", "spleen", "lymph node"], "liver": ["liver"],
           "lipids": ["liver", "small intestine"], "kidney": ["kidney"], "muscle": ["skeletal muscle"], "lung": ["lung"],
           "circulatory": ["heart muscle", "blood vessel"], "nervous": ["cerebral cortex"], "glucose": ["pancreas"]}
# print order of the status categories (order of the original analysis)
STATUS_ORDER = ["excluded_clonal_haematopoiesis", "confirmed", "opposite", "silent_measurable", "not_yet_measurable"]

z = zipfile.ZipFile(config.REF_DIR / "hpa_tissue.zip")
hpa = pd.read_csv(z.open(z.namelist()[0]), sep="\t").pivot_table(index="Gene", columns="Tissue", values="nTPM", aggfunc="max")
hpa_median = hpa.median(axis=1)

ann = annotation.set_index("gene_id")
N_EXOMES = 394841
rare_file = config.results("02_gene_sets/rare_variant_carriers.tsv")
if rare_file.exists():
    rare = pd.read_csv(rare_file, sep="\t").set_index("gene_id").carriers_final_plof
    carriers = rare.reindex(ann.index).fillna(ann.carriers_plof)
    print("pLoF carriers from rare variants (`02_gene_sets/03_rare_variant_carriers.py`)")
else:
    carriers = ann.carriers_plof
    print("pLoF carriers from the Genebass gene QC (`02_gene_sets/03_rare_variant_carriers.py` output not found)")
rows = []
for i, g in enumerate(GENES):
    for j, t in enumerate(TRAITS):
        s = Smat[i, j]
        if s == 0:
            continue
        o = TRAIT_TO_ORGAN[t]
        sp = (np.log2((hpa.loc[g, TISSUES[o]].max() + 1) / (hpa_median[g] + 1))
              if (o in TISSUES and g in hpa.index) else np.nan)
        rows.append(dict(gene_id=g, symbol=ann.symbol.get(g), trait=t, organ=o, expected_direction=int(s),
                         z_plof=RAW["plof"][i, j], z_missense=RAW["mislc"][i, j], z_synonymous=RAW["syn"][i, j],
                         carriers_plof=carriers.get(g), carrier_frequency_plof=carriers.get(g) / (2 * N_EXOMES),
                         tissue_specificity=sp))
X = pd.DataFrame(rows)
# z_a/2 1.96 + z_b 0.84; SE ~ 1/sqrt(carriers) for a rank-normalised trait
X["minimal_detectable_effect_sd"] = 2.80 / np.sqrt(X.carriers_plof.where(X.carriers_plof > 0))
best = np.where(np.abs(np.nan_to_num(X.z_plof)) >= np.abs(np.nan_to_num(X.z_missense)), X.z_plof, X.z_missense)
X["z_best"] = best
d = X.expected_direction * X.z_best
X["status"] = np.select([(np.abs(X.z_best) > 3) & (d > 0), (np.abs(X.z_best) > 3) & (d < 0),
                         X.minimal_detectable_effect_sd <= 0.2],
                        ["confirmed", "opposite", "silent_measurable"], "not_yet_measurable")
X.loc[X.symbol == "TET2", "status"] = "excluded_clonal_haematopoiesis"
X["specificity_tertile"] = X.groupby("organ").tissue_specificity.transform(
    lambda v: pd.qcut(v.rank(method="first"), 3, labels=[1, 2, 3]) if v.notna().sum() >= 6 else np.nan)

print("Cells per status:", X.status.value_counts().to_dict())
genes_per_status = X.groupby("status").gene_id.nunique()
print("Genes per status (at least one cell):",
      genes_per_status.reindex([s for s in STATUS_ORDER if s in genes_per_status.index]).to_dict())
k = X[np.isfinite(X.z_best) & (np.abs(X.z_best) > 2)]
print("\nCalibration (|z|>2): fraction in disease direction per specificity tertile")
for tt, x in k.groupby("specificity_tertile", observed=True):
    print(f"  tertile {tt}: {((x.expected_direction * x.z_best) > 0).mean():.3f} (n {len(x)})")

# Prospective: required carriers and cohort size. Expected effect uniformly 0.043 SD = median carrier effect on height
# (dominance analysis, `07_effect_size/03_dominance_coefficient.py`: -0.40 cm / 9.3 cm; not selected by significance). Effects of significant cells would be
# inflated by the winner's curse.
X["expected_effect_sd"] = 0.40 / 9.3
X["carriers_needed"] = np.ceil((2.80 / X.expected_effect_sd) ** 2)
X["cohort_size_needed"] = np.ceil(X.carriers_needed / (2 * X.carrier_frequency_plof.where(X.carrier_frequency_plof > 0)))
X["measurable_at_1_percent_today"] = X.carriers_plof >= X.carriers_needed
print(f"Cells in which a 1 % effect (0.043 SD) would already be measurable today: {int(X.measurable_at_1_percent_today.sum())}")
OPEN = X.status.isin(["not_yet_measurable", "silent_measurable"])
for label, N in [("0.5 million exomes", 5e5), ("1.4 million exomes", 1.4e6), ("5 million exomes", 5e6)]:
    print(f"  open pairs (without |z|>3), testable with 80 % power from {label}: "
          f"{int((OPEN & (X.cohort_size_needed <= N)).sum())}")

cols = ["gene_id", "symbol", "organ", "trait", "expected_direction", "tissue_specificity", "specificity_tertile",
        "carriers_plof", "carrier_frequency_plof", "minimal_detectable_effect_sd", "z_plof", "z_missense", "z_synonymous",
        "status", "measurable_at_1_percent_today", "expected_effect_sd", "carriers_needed", "cohort_size_needed"]
(X[cols].sort_values(["organ", "trait", "symbol"], key=definitions.organ_column_key)
 .to_csv(config.results("07_effect_size/carrier_atlas.tsv"), sep="\t", index=False, float_format="%.4g"))
today = datetime.date.today().isoformat()
V = X[OPEN][["gene_id", "symbol", "organ", "trait", "expected_direction", "specificity_tertile",
             "expected_effect_sd", "carriers_needed", "cohort_size_needed"]].sort_values("cohort_size_needed")
if "--freeze" in sys.argv:
    fv = config.results(f"07_effect_size/carrier_atlas_prediction_{today}.tsv")
    if fv.exists():
        print(f"Prediction {fv.name} already exists (recorded) -> NOT overwritten")
    else:
        V.to_csv(fv, sep="\t", index=False, float_format="%.4g")
    print(f"\nPrediction recorded: {fv.name}, {len(V)} pairs, {V.gene_id.nunique()} genes, "
          f"SHA-256 {hashlib.sha256(fv.read_bytes()).hexdigest()}")
else:
    V.to_csv(config.results("07_effect_size/carrier_atlas_open_pairs.tsv"), sep="\t", index=False, float_format="%.4g")
    print(f"\nOpen pairs: {len(V)} pairs, {V.gene_id.nunique()} genes (07_effect_size/carrier_atlas_open_pairs.tsv; no new prediction "
          f"recorded; the recorded prediction of October 20, 2026 is in prespecification/recorded_prediction)")
