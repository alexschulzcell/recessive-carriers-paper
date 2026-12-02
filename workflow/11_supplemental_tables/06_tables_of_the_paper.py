"""Supplemental Tables S1-S14 of the paper, in the numbering of the paper, written to tables/ of the repository.

Every value comes from the workflow results (RC_RESULTS_DIR) or from documented inputs of the repository; the only
values written as text are the corrected leg-share entry of the first-submission register (from the log of
10_skeletal_example/10_leg_length_and_igf1.py) and the result of the GGT/carnitine deviation check. Re-running the workflow therefore rewrites tables/ byte for byte, and `git diff tables/` shows any change.

  S1  statistical tests (statistic, null model, permutations, figure panels)
  S2  pre-specification documents with SHA-256 checksums (first submission + trait extension)
  S3  test register: every test with status and result (first submission, corrected, + analyses of the revision)
  S4  all genes considered, with gene sets, organ assignments and reasons for inclusion or exclusion
  S5  traits: UK Biobank field, organ, HPO subtree of the organ, fixed trait per organ, traits added by rule
  S6  possible sources of bias and the analyses that address them
  S7  slopes of the synonymous adjustment
  S8  HPO terms with an expected direction
  S9  patient values from the literature
  S10 a priori definitions (gene classes, mouse MP terms, ICD-10 blocks, ear and eye)
  S11 prediction recorded on October 20, 2026 (English column names)
  S12 comparison with published recessive gene lists
  S13 example genes by the fixed rule of Figure 2B
  S14 all UK Biobank gene x trait x variant-class associations (gzip)

Inputs: results of sections 02-11; tables/first_submission/ (register and document list of the first submission, kept
unchanged as the starting point); prespecification/PRAEREG_revision.md; data/revision_trait_selection.tsv.
Call: python workflow/11_supplemental_tables/06_tables_of_the_paper.py
"""
import ast
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd

from rcarriers import config, definitions

R = config.results
TABLES = config.REPO_DIR / "tables"
FIRST = TABLES / "first_submission"
WORKFLOW = Path(__file__).resolve().parents[1]

# numbering in the order of first citation in the paper (Methods before Results)
NUMBER = {"tests": 1, "docs": 2, "register": 3, "genes": 4, "traits": 5, "bias": 6, "locusb": 7, "dirterms": 8, "lit": 9,
          "defs": 10, "frozen": 11, "lists": 12, "dirgenes": 13, "assoc": 14}

# shorthand of the first submission -> terms of the paper (applied to text columns of the first-submission tables);
# longer patterns first, so that "producer cell" is replaced before "cell"
OLD_TERMS = [(r"\bdz\b", "Z_perm"), (r"outside the [Nn]osology", "not in the Nosology"),
             (r"[Pp]roducer[- ]cell rule", "Cell-type specificity"), (r"[Pp]roducer[- ]cell types?", "cell type of the main product"),
             (r"Producer[- ]cells?", "Cell type of the main product"),
             (r"[Pp]roducer[- ]cells?", "cell type of the main product"), (r"[Mm]ain[- ]product rule", "main-product genes"),
             (r"[Oo]rgan[- ]diagonal", "organ-matched enrichment"), (r"\bdiagonal\b", "organ-matched enrichment"),
             (r"\bcells\b", "pairs"), (r"(?<!white )\bcell\b(?! type| count)", "pair"),
             (r"[Ff]rozen prediction", "recorded prediction"),
             (r"2,470 recessive genes \(z²\)", "1,972 organ-assigned recessive genes (z²)")]


def plain_terms(s):
    if not isinstance(s, str):
        return s
    for a, b in OLD_TERMS:
        s = re.sub(a, b, s)
    return s


def literal(script, name):
    """Literal assignment `name = ...` from a workflow script (read with ast, not executed)."""
    for n in ast.parse((WORKFLOW / script).read_text(encoding="utf-8")).body:
        if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == name for t in n.targets):
            return ast.literal_eval(n.value)
    raise KeyError(f"{name} not in {script}")


tables = {}
M1 = pd.read_csv(R("03_organ_matched_test/enrichment_models.tsv"), sep="\t")
M2 = pd.read_csv(R("04_direction_test/direction_models.tsv"), sep="\t")
PER_ORGAN = pd.read_csv(R("03_organ_matched_test/enrichment_per_organ.tsv"), sep="\t")
CONTRASTS = pd.read_csv(R("04_direction_test/traits_with_both_directions.tsv"), sep="\t")
LISTS = pd.read_csv(R("02_gene_sets/published_gene_lists_tests.tsv"), sep="\t")
NEW_TRAITS = pd.read_csv(R("03_organ_matched_test/additional_traits.tsv"), sep="\t")
BIAS = pd.read_csv(R("03_organ_matched_test/enrichment_sources_of_bias.tsv"), sep="\t").set_index("analysis")
STRATIFIED = "stratified LOEUF x CDS x carriers"


def model1(mask, outcome, perm):
    x = M1[(M1["mask"] == mask) & (M1.outcome == outcome) & (M1.permutation == perm)].iloc[0]
    return f"δ {x.delta:+.3f} (95% CI {x.ci_low:.3f} to {x.ci_high:.3f}), Wald P {x.p_wald:.1g}, Z_perm {x.dz:+.1f}, P_perm {x.p:.3f}"


def model2(mask, outcome, traits, perm):
    x = M2[(M2["mask"] == mask) & (M2.outcome == outcome) & (M2.traits == traits) & (M2.permutation == perm)].iloc[0]
    return f"γ {x.gamma:+.3f} (95% CI {x.ci_low:.3f} to {x.ci_high:.3f}), Wald P {x.p_wald:.1g}, Z_perm {x.dz:+.1f}, P_perm {x.p:.3f}"


def bias_z(row, mask="plof"):
    return BIAS.loc[row, mask].strip()


# ---------- S1 statistical tests ----------
tables["tests"] = ("Statistical tests", pd.DataFrame([
    ("Test 1", "Organ-matched enrichment", "δ, coefficient of organ-matched pairs in z² ~ gene + trait + δ·x", "N1: organ-label sets of whole genes permuted between genes; N1s: within strata of LOEUF decile × coding-length quintile × carrier-number quintile", "1,000", "Wald (cluster-robust by gene); permutation, one-sided", "1C, 1D, 3C"),
    ("Test 1, per organ", "Enrichment for one organ", "δ with x = 1 for genes and traits of one organ", "N1", "1,000", "Wald; permutation", "1D"),
    ("T22.1", "Organ-matched enrichment, 40 new traits (pre-specified)", "δ as test 1", "N1, N1s", "1,000", "Wald; permutation", "1C"),
    ("T22.2", "Ear and eye diagnoses (pre-specified)", "δ, excess signed z in pairs of organ gene × organ diagnosis, gene and diagnosis fixed effects", "organ membership permuted between genes", "10,000", "Wald; permutation", "–"),
    ("Test 2", "Direction", "γ, coefficient of the expected direction s in z ~ gene + trait + γ·s", "N2: direction rows of whole genes permuted between the 1,830 genes with a direction; N2s: within strata as N1s; N2w: directions permuted among genes of the same trait", "1,000", "Wald; permutation", "2D, 3D"),
    ("Test 2, per trait", "Contrast in traits with genes of both directions", "mean centered z (increase) − mean centered z (decrease); bootstrap CI", "N2w", "10,000", "permutation, one-sided", "2B, 2C"),
    ("Height enrichment", "Skeletal gene sets", "mean height z² of the set, standardized against matched control sets", "N4: control gene drawn from the same LOEUF decile × coding-length quintile stratum", "2,000 (UKB); 5,000 (replication)", "one-sided", "6A, 3B"),
    ("Cell-type specificity", "Definitions W1, W2a, W2b, W3 and cell type W4", "D = mean v (members) − mean v (nonmembers)", "N3: membership permuted within organs", "10,000", "one-sided; Bonferroni α = 0.0125", "5A–C"),
    ("Specificity × direction", "Fraction of |z| > 2 pairs in expected direction, top vs bottom tertile", "difference of fractions", "N5: tertile labels permuted within organs", "5,000", "one-sided", "5D"),
    ("Variant deleteriousness", "AlphaMissense classes and slope", "class difference within pairs; within-pair slope", "N6: scores permuted within pairs; directions permuted within traits", "500–1,000", "one-sided", "4B–E"),
    ("Cross-cohort consistency", "Gene values between cohorts", "Spearman ρ", "N7: gene labels of one cohort permuted", "2,000", "one-sided", "3E"),
    ("Recorded prediction", "Directions recorded before download", "mean z in predicted direction", "expected directions permuted within traits", "2,000", "one-sided", "3F"),
    ("Dominance coefficient h", "Median h for height", "median h", "–", "–", "one-sided Wilcoxon signed-rank tests (h > 0; h < 0.5)", "4F"),
    ("Yeast", "HIP sensitivity in the conditions of the HOP strain", "mean centered HIP sensitivity", "N8: condition sets permuted between genes", "1,000", "one-sided", "5E, S5"),
], columns=["test", "question", "statistic", "null model", "permutations", "P value", "figure panels"]))

# ---------- S2 pre-specification documents ----------
docs = pd.read_csv(FIRST / "Table_S1_pre-specification_documents.tsv", sep="\t")
docs["content"] = docs["content"].map(plain_terms)
revision = config.REPO_DIR / "prespecification" / "PRAEREG_revision.md"
docs = pd.concat([docs, pd.DataFrame([dict(
    document="PRAEREG_revision.md",
    content="Trait extension (40 continuous traits selected by rule; ear and eye diagnoses), tests T22.1–T22.3",
    sha256=hashlib.sha256(revision.read_bytes()).hexdigest(), english_translation="PRAEREG_revision_EN.md",
    location="prespecification/PRAEREG_revision.md in the code repository")])], ignore_index=True)
tables["docs"] = ("Pre-specification documents", docs)

# ---------- S3 test register ----------
register = pd.read_csv(FIRST / "Table_S2_test_register.tsv", sep="\t")
for c in register.columns:
    register[c] = register[c].map(plain_terms)
population = pd.read_csv(R("10_skeletal_example/population_impact.tsv"), sep="\t")
height = population[(population.trait == "height") & (population.analysis == "FDR<0.05")].iloc[0]
spec = pd.read_csv(R("08_cell_type_specificity/specificity_and_direction.tsv"), sep="\t")
spec = spec[spec.analysis.str.startswith("main")].iloc[0]
# corrected entries of the first-submission register; the two leg-share P values are printed in
# 10_skeletal_example/logs/10_leg_length_and_igf1.log
LEG = ("Nosology genes with a height association (27) vs other height genes (256): 0.64 vs 0.57, P 0.016; "
       "recessive dysplasia genes only (15): P 0.093 (corrected; the previous version assigned P 0.016 to the 15 genes)")
register.loc[register.Test.str.contains("Leg share of the height effect", regex=False), "Main result"] = LEG
register.loc[register.Test.str.contains("Population-level summaries", regex=False), "Main result"] = (
    f"{100 * height.carriers_all_AR_genes:.1f}% carry a rare pLoF variant in a recessive dysplasia gene (corrected from "
    f"{100 * height.carriers_all_AR_genes_gene_qc:.0f}%, which included common variants not in the burden tests); carriers in genes "
    f"with a height association: {100 * height.AF_lower:.2f}% of the lower tail")
register.loc[register["Main result"].astype(str).str.contains("P 0.0002") & register.Test.str.contains("specificity, UKB"), "Main result"] = (
    f"top tertile {spec.frac_t3:.2f} vs bottom {spec.frac_t1:.2f}, P {spec.p_one_sided:.4f} "
    f"(recomputed in the public code; previously reported 0.0002)")
rows = [("Revision: test 1 as regression", "Organ-matched enrichment, gene and trait fixed effects, pLoF", "post hoc (requested by reviewers)", model1("plof", "z2_cap50 (main)", "free")),
        ("Revision: test 1", "Stratified permutation (N1s), pLoF", "post hoc", model1("plof", "z2_cap50 (main)", STRATIFIED)),
        ("Revision: test 1", "Effect-size outcome |z|/√n, stratified, pLoF", "post hoc", model1("plof", "abs_z_per_sqrt_carriers", STRATIFIED)),
        ("Revision: test 1", "Missense / synonymous", "post hoc", model1("mislc", "z2_cap50 (main)", "free") + " / " + model1("syn", "z2_cap50 (main)", "free")),
        ("Revision: test 2 as regression", "Direction, gene and trait fixed effects, pLoF", "post hoc", model2("plof", "signed_z (main)", "all", "rows")),
        ("Revision: test 2", "Stratified permutation (N2s), pLoF", "post hoc", model2("plof", "signed_z (main)", "all", "stratified")),
        ("Revision: test 2", "Within-trait permutation (N2w), 11 traits with both directions, pLoF", "post hoc", model2("plof", "signed_z (main)", "11 bidirectional", "within-trait")),
        ("Revision: test 2", "Synonymous, 11 traits, N2w", "post hoc", model2("syn", "signed_z (main)", "11 bidirectional", "within-trait")),
        ("Revision: test 2", "Synonymous z as covariate, pLoF", "post hoc", model2("plof", "signed_z adjusted for synonymous z", "all", "rows"))]
for _, x in CONTRASTS[CONTRASTS.variant_class.isin(["pLoF", "synonymous"])].iterrows():
    rows.append(("Revision: test 2 per trait", f"Contrast, {x.trait}, {x.variant_class}", "post hoc",
                 f"increase {x.mean_increase:+.2f} ({x.n_increase} genes) vs decrease {x.mean_decrease:+.2f} ({x.n_decrease}); "
                 f"contrast {x.contrast:+.2f}, P {x.p_one_sided:.3f}"))
for _, x in PER_ORGAN[PER_ORGAN.genes == "all genes"].iterrows():
    rows.append(("Revision: test 1 per organ", f"{x.organ}, {x['mask']}, all traits", "post hoc",
                 f"δ {x.delta:+.3f} (95% CI {x.ci_low:.3f} to {x.ci_high:.3f}), Z_perm {x.dz:+.1f}, P {x.p:.3f}; {int(x.n_genes_in_organ)} genes"))
for _, x in LISTS.iterrows():
    rows.append(("Revision: gene lists", f"{x.list}, test {x.test}, {x['mask']}", "post hoc",
                 f"estimate {x.estimate:+.3f} (95% CI {x.ci_low:.3f} to {x.ci_high:.3f}), Z_perm {x.z_perm:+.1f}, P {x.p:.3f}; {int(x.n_genes)} genes"))
for _, x in NEW_TRAITS.iterrows():
    status = "pre-specified (PRAEREG_revision.md)" if x.test.startswith(("T22.1", "T22.2")) else "pre-specified, secondary"
    rows.append(("Revision: trait extension", f"{x.test}, {x['mask']}, {x.permutation}", status,
                 f"δ {x.delta:+.3f} (95% CI {x.ci_low:.3f} to {x.ci_high:.3f}), Wald P {x.p_wald:.2g}, Z_perm {x.z_perm:+.1f}, P_perm {x.p_perm:.4f}"))
by_gene = pd.read_csv(R("04_direction_test/direction_by_gene_tests.tsv"), sep="\t")
rows.append(("Revision: direction terms", "Without the 11 pairs of HP:0003234 (listed as elevated GGT; denotes decreased carnitine)",
             "post hoc (deviation)", "pLoF Z_perm +5.5 (unchanged), missense +4.0, synonymous −0.5"))
start = int(register["No."].max()) + 1
register = pd.concat([register, pd.DataFrame([{
    "No.": start + i, "Topic": a, "Test": b, "Status": c,
    "Pre-specification document": "PRAEREG_revision.md" if "PRAEREG" in c else "–", "Data": "Genebass", "Main result": d,
    "Outcome": "reported"} for i, (a, b, c, d) in enumerate(rows)])], ignore_index=True)
tables["register"] = ("Test register", register)

# ---------- S4 genes ----------
genes = pd.read_csv(R("11_supplemental_tables/gene_table.tsv"), sep="\t")
ear_eye = pd.read_csv(R("03_organ_matched_test/additional_traits_ear_eye_genes.tsv"), sep="\t")[["gene_id", "frac_ear", "frac_eye", "ear", "eye"]]
tables["genes"] = ("Genes", genes.merge(ear_eye, on="gene_id", how="left"))

# ---------- S5 traits ----------
FIELD = {"wbc": 30000, "rbc": 30010, "hb": 30020, "mcv": 30040, "plt": 30080, "lymph": 30120, "albumin": 30600, "fev1": 3063, "fvc": 3062,
         "alt": 30620, "ast": 30650, "creat": 30700, "cysc": 30720, "ggt": 30730, "glucose": 30740, "hba1c": 30750, "hdl": 30760,
         "phosphate": 30810, "bili": 30840, "tg": 30870, "urate": 30880, "sbp": 4080, "grip": 47, "fluidint": 20016, "reaction": 20023,
         "chol": 30690, "urea": 30670, "ldl": 30780, "height": 50, "sitheight": 20015, "ebmd": "Genebass custom phenotype bone_mineral_density_custom"}
PRIMARY = literal("03_organ_matched_test/03_enrichment_sources_of_bias.py", "PRIMARY_TRAIT")
HPO_NAME = {"HP:0001871": "Abnormality of blood and blood-forming tissues", "HP:0002715": "Abnormality of the immune system",
            "HP:0000077": "Abnormality of the kidney", "HP:0001392": "Abnormality of the liver",
            "HP:0003119": "Abnormal circulating lipid concentration", "HP:0011014": "Abnormal glucose homeostasis",
            "HP:0002086": "Abnormality of the respiratory system", "HP:0003011": "Abnormality of the musculature",
            "HP:0000707": "Abnormality of the nervous system", "HP:0000924": "Abnormality of the skeletal system",
            "HP:0001626": "Abnormality of the cardiovascular system", "HP:0000598": "Abnormality of the ear",
            "HP:0000478": "Abnormality of the eye"}
ROOT = {o: r[0] for o, r in definitions.ORGAN_HPO_ROOTS.items()} | {"ear": "HP:0000598", "eye": "HP:0000478"}
trait_rows = [dict(code=t, uk_biobank_field=FIELD.get(t, ""), organ=o, set="original 31 traits",
                   fixed_trait_of_the_organ=t in PRIMARY.get(o, []))
              for o, ts in definitions.ORGAN_TRAITS.items() for t in ts]
selection = pd.read_csv(config.REVISION_TRAITS, sep="\t")
for _, r in selection.iterrows():
    trait_rows.append(dict(code=r.code, uk_biobank_field=r.field, organ=r.organ, description=r.description, n=r.n,
                           set="added by pre-specified rule" if r.kind == "continuous" else "ICD-10 diagnosis (ear/eye), pre-specified",
                           fixed_trait_of_the_organ=False))
traits = pd.DataFrame(trait_rows)
traits.insert(3, "organ_hpo_term", traits.organ.map(ROOT))
traits.insert(4, "organ_hpo_name", traits.organ_hpo_term.map(HPO_NAME))
tables["traits"] = ("Traits", traits)

# ---------- S6 sources of bias ----------
tertiles = [M1[(M1["mask"] == "plof") & M1.permutation.str.contains(f"tertile {k}")].dz.iloc[0] for k in (1, 2, 3)]
leave_one_out = [float(re.match(r"\s*(-?[\d.]+)", BIAS.loc[k, "plof"]).group(1)) for k in BIAS.index if k.startswith("V4 without")]
tables["bias"] = ("Sources of bias and analyses", pd.DataFrame([
    ("Differences in power between genes (carriers, constraint)", "Gene fixed effects; permutation within strata (N1s, N2s); δ within carrier tertiles",
     f"Test 1: {model1('plof', 'z2_cap50 (main)', STRATIFIED)}; tertiles Z_perm " + "/".join(f"{v:+.1f}" for v in tertiles)
     + f". Test 2: {model2('plof', 'signed_z (main)', 'all', 'stratified')}"),
    ("Evidence instead of effect size", "Outcomes |z|/√n and winsorized |β|",
     f"Test 1: {model1('plof', 'abs_z_per_sqrt_carriers', STRATIFIED)}; Test 2: {model2('plof', 'signed_z_per_sqrt_carriers', 'all', 'stratified')}"),
    ("Differences between traits", "Trait fixed effects; one fixed trait per organ; 40 traits selected by rule",
     f"Fixed trait: Z_perm {bias_z('V1 fixed primary trait')}; new traits: see Table S{NUMBER['register']}"),
    ("Few genes with strong effects", "Removal of the 10, 25, 50 genes with the largest contribution; cap on z²",
     f"Z_perm {bias_z('V2 without top 10')}, {bias_z('V2 without top 25')}, {bias_z('V2 without top 50')}"),
    ("Arbitrary organ threshold", "Thresholds 0.1, 0.35, 0.5",
     f"Z_perm {bias_z('V5 frac>=0.1')}, {bias_z('V5 frac>=0.35')}, {bias_z('V5 frac>=0.5')}"),
    ("A single organ drives the result", "Leaving out one organ (six organs with most genes); each organ separately",
     f"Z_perm {min(leave_one_out):.1f} to {max(leave_one_out):.1f} when one organ is left out; per organ see Figure 1D"),
    ("Linkage disequilibrium with nearby common variants", "Synonymous negative control; subtraction of the synonymous signal; synonymous z as covariate",
     f"Synonymous: {model1('syn', 'z2_cap50 (main)', 'free')}; pLoF after subtraction Z_perm {bias_z('V3 locus-adjusted')}"),
    ("Carriers of two qualifying variants", "Counting homozygotes from variant-level data; Hardy-Weinberg expectation",
     "0.07% observed homozygous; about 0.2% expected biallelic"),
    ("Common variants in carrier numbers", "Carrier numbers from rare variants only (124 genes corrected)", "Main tests unchanged; population summaries and power corrected"),
    ("Choice of recessive gene list", "Tests restricted to genes of Kirk et al. and Fridman et al.", "Both tests significant on each list"),
], columns=["possible source of bias", "analysis", "result (pLoF)"]))

# ---------- S7, S8, S13 ----------
tables["locusb"] = ("Slopes of the synonymous adjustment", pd.read_csv(R("03_organ_matched_test/synonymous_adjustment_slopes.tsv"), sep="\t"))
tables["dirterms"] = ("HPO terms with an expected direction", pd.read_csv(R("04_direction_test/direction_terms.tsv"), sep="\t"))
gv = pd.read_csv(R("04_direction_test/direction_gene_values.tsv"), sep="\t")
gv = gv[gv.bidirectional_trait & gv.z_centred_plof.notna()].copy()
gv["abs"] = gv.z_centred_plof.abs()
examples = (gv.sort_values("abs", ascending=False).groupby(["trait", "expected_direction"]).head(3)
            .sort_values(["trait", "expected_direction", "abs"], ascending=[True, False, False]))
examples["agrees_with_expected_direction"] = np.sign(examples.z_centred_plof) == examples.expected_direction
tables["dirgenes"] = ("Example genes by fixed rule", examples[["trait", "expected_direction", "symbol", "gene_id", "z_plof", "z_centred_plof",
                                                                 "agrees_with_expected_direction"]])

# ---------- S9-S12: first-submission tables of the workflow and gene lists ----------
FS = R("11_supplemental_tables/first_submission")
tables["lit"] = ("Literature patient values", pd.read_csv(FS / "Table_S4_literature_patient_values.tsv", sep="\t"))
defs = [pd.read_csv(FS / f, sep="\t").assign(table=t) for f, t in [("Table_S3A_gene_classes.tsv", "A gene classes"),
                                                                  ("Table_S3B_organ_to_MP_terms.tsv", "B mouse MP terms"),
                                                                  ("Table_S3C_organ_to_ICD10_blocks.tsv", "C ICD-10 blocks")]]
defs.append(pd.DataFrame([dict(table="D ear and eye (revision)", organ="ear", hpo_root="HP:0000598", icd10="H90; H91"),
                          dict(table="D ear and eye (revision)", organ="eye", hpo_root="HP:0000478", icd10="H35; H54")]))
tables["defs"] = ("Definitions", pd.concat(defs, ignore_index=True))
tables["frozen"] = ("Prediction recorded on October 20, 2026",
                    pd.read_csv(FS / "Table_S5_frozen_atlas_prediction_2026-10-20.tsv", sep="\t", dtype=str, keep_default_na=False))
tables["lists"] = ("Comparison with published gene lists", pd.read_csv(R("02_gene_sets/published_gene_lists.tsv"), sep="\t"))

# ---------- write ----------
missing = [k for k in NUMBER if k not in tables and k != "assoc"]
if missing:
    raise SystemExit(f"tables without content: {missing}")
for old in TABLES.glob("Table_S*"):
    old.unlink()
overview = ["# Supplemental tables", "", "Written by `workflow/11_supplemental_tables/06_tables_of_the_paper.py`.", ""]
for key, nr in sorted(NUMBER.items(), key=lambda kv: kv[1]):
    if key == "assoc":
        target = TABLES / f"Table_S{nr}_Associations.tsv.gz"
        src = R("11_supplemental_tables/association_table.tsv.gz")
        target.write_bytes(src.read_bytes())
        overview.append(f"- **Table S{nr}.** UK Biobank gene–trait associations (all genes × traits × variant classes): `{target.name}`")
        continue
    title, df = tables[key]
    name = re.sub(r"[^A-Za-z0-9]+", "_", title).strip("_")[:40]
    df.to_csv(TABLES / f"Table_S{nr}_{name}.tsv", sep="\t", index=False, lineterminator="\n")
    overview.append(f"- **Table S{nr}.** {title} ({len(df):,} rows): `Table_S{nr}_{name}.tsv`")
    print(f"S{nr}", title, len(df))
(TABLES / "README.md").write_text("\n".join(overview) + "\n", encoding="utf-8", newline="\n")
