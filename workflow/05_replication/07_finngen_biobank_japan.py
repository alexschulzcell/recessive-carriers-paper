"""Pre-specified replication in FinnGen (F1-F8, PRAEREG_finngen.md) and BioBank Japan (B1-B8, PRAEREG_bbj.md).

The methods are those of the earlier replication analyses, applied unchanged to one cohort (replication_tests.py):
    1-3  (F1-F3 / B1-B3)  tests T1-T3 of `05_replication/01_independent_cohorts.py` (undirected z2: height enrichment, organ-matched enrichment, main-product analysis W1/W2b)
    4    (F4 / B4)        test T10-8b of `05_replication/04_direction_variant_level.py` (gene-specific direction, Stouffer gene z); a second line combines the
                          result with Genes & Health (`05_replication/04_direction_variant_level.py`, no sample overlap) by Fisher's method
    5    (F5 / B5)        P1: prediction recorded on October 20, 2026
    6    (F6 / B6)        P2: gene-level consistency with UK Biobank and with Genes & Health
    7    (F7 / B7)        P4: skeletal mechanism for height (matrix genes vs cilium + lysosome genes)
    8    (F8 / B8)        P5: dominance coefficient h for height, with the carrier effect beta_het per gene taken as the
                          inverse-variance weighted mean of the pLoF variant betas (oriented to the LoF allele)
Only the reader is new: the pre-filtered files written by `01_download/09_finngen.py` and `01_download/10_biobank_japan.py`.
Trait -> organ assignment a priori as in `03_organ_matched_test/01_gene_trait_matrix.py`.

Inputs:  config.REPLICATION_DIR/finngen or /bbj (<trait>.tsv.gz), inputs of `05_replication/01_independent_cohorts.py` and `05_replication/04_direction_variant_level.py`, the recorded prediction,
         07_effect_size/patient_values.tsv, 07_effect_size/dominance_coefficient_height.tsv, 05_replication/direction_variant_level.tsv, config.GH_BURDEN_DIR
Outputs: 05_replication/<cohort>_tests_1-3.tsv, <cohort>_test_4.tsv, <cohort>_tests_5-8.tsv (cohort = finngen or biobank_japan);
         gene statistics cached in cache/replication_gene_stats_<fg|bbj>/ and cache/replication_signed_gene_stats_<fg|bbj>/
Usage:   python workflow/05_replication/07_finngen_biobank_japan.py FG      (FinnGen)
         python workflow/05_replication/07_finngen_biobank_japan.py BBJ     (BioBank Japan)
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import combine_pvalues

from rcarriers import definitions
from rcarriers import config
from rcarriers import replication_tests as rt
from rcarriers.direction_map import build_direction_map

COHORT = sys.argv[1]
BASE_TRAITS = ["height", "hb", "mcv", "rbc", "plt", "wbc", "lymph", "creat", "urate", "urea", "phosphate", "alt", "ast", "ggt",
               "bili", "albumin", "ldl", "hdl", "tg", "chol", "glucose", "hba1c"]
SETTINGS = {"FG": ("finngen", "finngen", "hg38", BASE_TRAITS + ["cysc"], "F"),
            "BBJ": ("bbj", "biobank_japan", "hg19", BASE_TRAITS + ["sbp"], "B")}
folder, out_name, BUILD, TRAITS, test_prefix = SETTINGS[COHORT]
cohort_dir = config.REPLICATION_DIR / folder
missing = [k for k in TRAITS if not (cohort_dir / f"{k}.tsv.gz").exists()]
assert not missing, f"missing files: {missing}"
print(f"Cohort {COHORT}: {folder}, {BUILD}, {len(TRAITS)} traits", flush=True)

# trait -> organ, a priori as in the organ-matched test (PRAEREG_finngen.md, PRAEREG_bbj.md)
TRAIT_TO_ORGAN = {"height": "skeletal", "hb": "blood", "mcv": "blood", "rbc": "blood", "plt": "blood", "wbc": "immune",
                  "lymph": "immune", "creat": "kidney", "cysc": "kidney", "urate": "kidney", "urea": "kidney", "phosphate": "kidney",
                  "alt": "liver", "ast": "liver", "ggt": "liver", "bili": "liver", "albumin": "liver", "ldl": "lipids", "hdl": "lipids",
                  "tg": "lipids", "chol": "lipids", "glucose": "glucose", "hba1c": "glucose", "sbp": "circulatory"}
sources = {COHORT: [(k, BUILD, lambda k=k: rt.read_finngen_bbj(cohort_dir, k)) for k in TRAITS]}
cache_suffix = COHORT.lower()
ann = rt.VariantAnnotation()
annotation = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t")

# ======================= 1-3: tests T1-T3 of `05_replication/01_independent_cohorts.py` =======================
print(f"\n########## {COHORT} {test_prefix}1-{test_prefix}3 (method of `05_replication/01_independent_cohorts.py`: height, organ-matched enrichment z2, rule W1/W2b) ##########", flush=True)
rng = np.random.default_rng(23)
stats = rt.load_gene_stats(sources, ann, config.cache(f"replication_gene_stats_{cache_suffix}"))
rows = []
rt.t1_height_enrichment(stats, sources, rt.matched_strata_annotation(annotation), rng, rows)
organ_fractions = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
rt.t2_organ_matched_enrichment(stats, sources, organ_fractions[organ_fractions.frac >= 0.2], TRAIT_TO_ORGAN, rng, rows)
rt.t3_main_product_genes(stats, sources, rt.load_main_product_units(), TRAIT_TO_ORGAN, rng, rows)
pd.DataFrame(rows).to_csv(config.results(f"05_replication/{out_name}_tests_1-3.tsv"), sep="\t", index=False)

# ======================= 4: test T10-8b of `05_replication/04_direction_variant_level.py` =======================
print(f"\n########## {COHORT} {test_prefix}4 (method of `05_replication/04_direction_variant_level.py`: gene-specific direction, Stouffer) ##########", flush=True)
dm = build_direction_map()
rng = np.random.default_rng(35)
signed = rt.signed_by_cohort_and_set(
    rt.load_gene_stats(sources, ann, config.cache(f"replication_signed_gene_stats_{cache_suffix}"), signed=True))
R4 = rt.directional_tests(signed, [COHORT], dm, rng)
R4.to_csv(config.results(f"05_replication/{out_name}_test_4.tsv"), sep="\t", index=False, float_format="%.4f")
gh35 = pd.read_csv(config.results("05_replication/direction_variant_level.tsv"), sep="\t")
print("\nFisher combination with Genes & Health only (variant based, `05_replication/04_direction_variant_level.py`; no sample overlap):")
for s in ("plof", "coding"):
    a = R4[(R4.analysis == "primary") & (R4.set == s)].p
    b = gh35[(gh35.analysis == "primary") & (gh35.cohort == "GH") & (gh35.set == s)].p
    if len(a) and len(b):
        print(f"  {s}: {COHORT} p {a.iloc[0]:.4f}, G&H p {b.iloc[0]:.4f} -> Fisher p {combine_pvalues([a.iloc[0], b.iloc[0]], method='fisher')[1]:.2g}")

# ======================= 5-8: P1, P2, P4, P5 =======================
print(f"\n########## {COHORT} {test_prefix}5-{test_prefix}8 (P1, P2, P4, P5) ##########", flush=True)
cohort_z = {"plof": signed[(COHORT, "plof")], "plofmis": signed[(COHORT, "coding")]}   # plofmis = pLoF + coding variants

# beta_het per gene: pLoF variants with MAF < 1 %, oriented to the LoF allele (as in `05_replication/04_direction_variant_level.py`), inverse-variance weighted
lofd = ann.lof_dict(BUILD)
d = rt.read_finngen_bbj(cohort_dir, "height")
d = d[np.isfinite(d.z) & (d.maf < 0.01)]
acc = {}
for ch, pos, ref, alt, b, se in zip(d.ch.astype(str), d.pos.astype(int), d.ref.astype(str), d.alt.astype(str), d.beta, d.se):
    g = lofd.get((ch, pos, ref, alt))
    sign = 1
    if g is None and lofd.get((ch, pos, alt, ref)):
        g = lofd[(ch, pos, alt, ref)]
        sign = -1
    if g:
        w = 1 / se ** 2
        a = acc.setdefault(g, [0.0, 0.0])
        a[0] += w * sign * b
        a[1] += w
beta_het = {g: s / w for g, (s, w) in acc.items()}
print(f"  beta_het for {len(beta_het)} genes with pLoF variants (height)")

rng = np.random.default_rng(45)
rows = []
print(f"=== {COHORT} {test_prefix}5 (P1) recorded prediction ===")
rt.recorded_prediction_test(definitions.load_recorded_prediction(), cohort_z, rng, rows)

print(f"\n=== {COHORT} {test_prefix}6 (P2) consistency across cohorts (gene score = mean of s*z over direction pairs, pLoF) ===")
ukb = rt.ukb_gene_scores(dm)
cohort_scores = rt.gene_scores(dm.directions, lambda g, t: cohort_z["plof"][t].get(g, np.nan) if t in cohort_z["plof"] else np.nan)
Zg = rt.genes_and_health_burden_z()
gh_scores = rt.gene_scores(dm.directions, lambda g, t: Zg[t].get(g, np.nan) if t in Zg else np.nan)
rt.cohort_consistency([(ukb, cohort_scores, "UKB", COHORT), (cohort_scores, gh_scores, COHORT, "G&H")], rng, rows)

print(f"\n=== {COHORT} {test_prefix}7 (P4) skeletal mechanism (height) ===")
rt.skeletal_mechanism_test({"plof": signed[(COHORT, "plof")]["height"], "coding": signed[(COHORT, "coding")]["height"]}, rows)

print(f"\n=== {COHORT} {test_prefix}8 (P5) h (height, beta_het from pLoF betas) ===")
rt.dominance_h_height(beta_het, rows)
pd.DataFrame(rows).to_csv(config.results(f"05_replication/{out_name}_tests_5-8.tsv"), sep="\t", index=False, float_format="%.4f")
print("\ndone")
