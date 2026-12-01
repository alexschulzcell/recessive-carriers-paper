"""Long table of all UK Biobank gene-burden associations used in this study: gene x trait x variant class.

Added for the AJHG revision (reviewer 2, points 25-27: values shown in figures could not be found in the supplementary
tables). With this table every gene-level UK Biobank value of every figure can be looked up.
Rows: genes of the master gene table (`11_supplemental_tables/03_gene_table.py`) x all Genebass traits used anywhere in the study x pLoF / missense|LC /
synonymous. Columns: gene_id, symbol, trait, trait_name, ukb_field (Genebass analysis id), organ (for the 31 organ traits),
variant_class, beta (burden effect on the rank-normalised trait, or log odds for diagnoses), p, z (signed, uncapped),
z_capped (|z| <= sqrt(50), as used in the organ and direction analyses), carriers, analysed (Genebass gene QC passed and
>= 10 carriers; rows with analysed = False were not used).

Inputs: Genebass burden files (`01_download/02_genebass_skeletal_traits.py`, `01_download/03_genebass_organ_traits.py`), 11_supplemental_tables/gene_table.tsv (`11_supplemental_tables/03_gene_table.py`).
Output: 11_supplemental_tables/association_table.tsv.gz (in RC_RESULTS_DIR).
Call: python workflow/11_supplemental_tables/04_association_table.py
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from rcarriers import definitions
from rcarriers import config

TRAIT_INFO = {  # code: (name, Genebass analysis id)
    "height": ("standing height", "continuous-50-both_sexes--irnt"),
    "sitheight": ("sitting height", "continuous-20015-both_sexes--irnt"),
    "ebmd": ("heel bone mineral density", "continuous-bone_mineral_density_custom-both_sexes--custom"),
    "oa_hip": ("hip osteoarthritis (ICD-10 M16)", "icd_first_occurrence-131870-both_sexes--"),
    "oa_knee": ("knee osteoarthritis (ICD-10 M17)", "icd_first_occurrence-131872-both_sexes--"),
    "oa_poly": ("polyarthrosis (ICD-10 M15)", "icd_first_occurrence-131868-both_sexes--"),
    "osteopor": ("osteoporosis (ICD-10 M81)", "icd_first_occurrence-131964-both_sexes--"),
    "fract5y": ("fracture in the last 5 years", "categorical-2463-both_sexes--"),
    "alp": ("alkaline phosphatase", "continuous-30610-both_sexes--irnt"),
    "calcium": ("calcium", "continuous-30680-both_sexes--irnt"),
    "bmi": ("body mass index", "continuous-21001-both_sexes--irnt"),
    "ldl": ("LDL cholesterol", "continuous-30780-both_sexes--irnt"),
    "wbc": ("white blood cell count", "continuous-30000-both_sexes--irnt"),
    "rbc": ("red blood cell count", "continuous-30010-both_sexes--irnt"),
    "hb": ("hemoglobin", "continuous-30020-both_sexes--irnt"),
    "mcv": ("mean corpuscular volume", "continuous-30040-both_sexes--irnt"),
    "plt": ("platelet count", "continuous-30080-both_sexes--irnt"),
    "lymph": ("lymphocyte count", "continuous-30120-both_sexes--irnt"),
    "albumin": ("albumin", "continuous-30600-both_sexes--irnt"),
    "fev1": ("FEV1", "continuous-3063-both_sexes--irnt"),
    "fvc": ("FVC", "continuous-3062-both_sexes--irnt"),
    "alt": ("alanine aminotransferase", "continuous-30620-both_sexes--irnt"),
    "ast": ("aspartate aminotransferase", "continuous-30650-both_sexes--irnt"),
    "creat": ("creatinine", "continuous-30700-both_sexes--irnt"),
    "cysc": ("cystatin C", "continuous-30720-both_sexes--irnt"),
    "ggt": ("gamma-glutamyltransferase", "continuous-30730-both_sexes--irnt"),
    "glucose": ("glucose", "continuous-30740-both_sexes--irnt"),
    "hba1c": ("HbA1c", "continuous-30750-both_sexes--irnt"),
    "hdl": ("HDL cholesterol", "continuous-30760-both_sexes--irnt"),
    "igf1": ("IGF-1", "continuous-30770-both_sexes--irnt"),
    "phosphate": ("phosphate", "continuous-30810-both_sexes--irnt"),
    "bili": ("total bilirubin", "continuous-30840-both_sexes--irnt"),
    "tg": ("triglycerides", "continuous-30870-both_sexes--irnt"),
    "urate": ("urate", "continuous-30880-both_sexes--irnt"),
    "sbp": ("systolic blood pressure", "continuous-4080-both_sexes--irnt"),
    "grip": ("hand grip strength (right)", "continuous-47-both_sexes--irnt"),
    "fluidint": ("fluid intelligence score", "continuous-20016-both_sexes--irnt"),
    "reaction": ("reaction time", "continuous-20023-both_sexes--irnt"),
    "chol": ("total cholesterol", "continuous-30690-both_sexes--irnt"),
    "urea": ("urea", "continuous-30670-both_sexes--irnt"),
}
T2O = {t: o for o, ts in definitions.ORGAN_TRAITS.items() for t in ts}
SETS = {"plof": "pLoF", "mislc": "missense|LC", "syn": "synonymous"}
LABEL = {"plof": "plof", "mislc": "missense", "syn": "synonymous"}

G = pd.read_csv(config.results("11_supplemental_tables") / "gene_table.tsv", sep="\t")
parts = []
for t, (name, aid) in TRAIT_INFO.items():
    for s, sname in SETS.items():
        f = config.GENEBASS_DIR / f"genebass_{t}_{s}.tsv.gz"
        if not f.exists():
            continue
        g = pd.read_csv(f, sep="\t")[["gene_id", "BETA_Burden", "Pvalue_Burden"]].dropna().drop_duplicates("gene_id")
        g = g[g.gene_id.isin(G.gene_id)]
        z = np.sign(g.BETA_Burden) * norm.isf(g.Pvalue_Burden.clip(1e-300) / 2)
        x = pd.DataFrame({"gene_id": g.gene_id, "trait": t, "trait_name": name, "genebass_analysis": aid,
                          "organ": T2O.get(t, ""), "variant_class": sname, "beta": g.BETA_Burden, "p": g.Pvalue_Burden,
                          "z": z, "z_capped": np.sign(z) * np.minimum(np.abs(z), np.sqrt(50))})
        lab = LABEL[s]
        x = x.merge(G[["gene_id", "symbol", f"carriers_{lab}", f"analysed_{lab}"]].rename(
            columns={f"carriers_{lab}": "carriers", f"analysed_{lab}": "analysed"}), on="gene_id", how="left")
        parts.append(x)
R = pd.concat(parts)[["gene_id", "symbol", "trait", "trait_name", "genebass_analysis", "organ", "variant_class", "beta",
                      "p", "z", "z_capped", "carriers", "analysed"]].sort_values(["symbol", "trait", "variant_class"])
R.to_csv(config.results("11_supplemental_tables") / "association_table.tsv.gz", sep="\t", index=False, float_format="%.5g")
print(f"Association table: {len(R)} rows; {R.gene_id.nunique()} genes; {R.trait.nunique()} traits; "
      f"analysed rows {int(R.analysed.sum())}")
