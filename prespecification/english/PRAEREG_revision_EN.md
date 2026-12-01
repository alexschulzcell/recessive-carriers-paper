# PRAEREG_revision – Extension of the trait set (stage 22)

*English translation of `PRAEREG_revision.md`. The German original is authoritative; its SHA-256 is given in Table S1.*

**Fixed on 1 December 2026, before the data listed below were downloaded.**
Reason: AJHG review AJHG-D-26-00988, reviewer 2, points 11–13 (hearing and vision missing, few nervous-system and cardiovascular traits, justification of the 31 traits).

Known beforehand: all results for the original 31 traits (scripts 14, 20, 31, 52, 53) and for the 122 ICD-10 diagnoses of PRAEREG_diagnosen.md (script 39); the Genebass phenotype list (metadata only: field, description, category, sample size). **No** association result for the new traits and diagnoses listed below had been viewed or downloaded.

---

## 1. Question
Does the enrichment of carrier associations among organ-matched gene–trait pairs (test 1 of the study) also hold for traits that were not part of the original selection? Do carriers in genes of recessive hearing or vision disorders more often have the corresponding diagnoses?

## 2. Data
Genebass (UK Biobank, 394,841 exomes), gene burden tests with the variant classes pLoF, missense|LC and synonymous, retrieved through the same API as in scripts 13 and 39a. Genes, organ assignment (HPO fraction ≥ 0.2), gene filters (Genebass quality flag, ≥ 10 carriers) and capping (*z*² ≤ 50 or |*z*| ≤ √50) as in scripts 14, 39 and 52.

### 2.1 Rule for new continuous traits
All traits in the Genebass phenotype list that meet **all** of the following conditions:
1. `trait_type = continuous`, both sexes, modifier `irnt`;
2. n ≥ 100,000;
3. category "Blood assays", "Urine assays", "Cognitive function" or "Physical measures" excluding "Anthropometry" (body size and body composition are not assigned to an organ);
4. not already among the 31 traits of the study;
5. if several fields measure the same quantity (left/right, online/assessment centre, "best measure", "predicted", T-score, pulse rate from two devices), only the field with the largest n counts; if that field is already among the 31 traits, the quantity is dropped;
6. unambiguous assignment to exactly one of the 11 organs according to Table 2.2; otherwise the trait is dropped (list 2.3).

### 2.2 Result of the rule and organ assignment (40 traits)

| Organ | Traits (UKB field) | n |
|---|---|---|
| Blood | haematocrit (30030), MCH (30050), MCHC (30060), RDW (30070), plateletcrit (30090), MPV (30100), PDW (30110), reticulocyte % (30240), reticulocyte count (30250), mean reticulocyte volume (30260), mean sphered cell volume (30270), immature reticulocyte fraction (30280), HLS reticulocyte % (30290), HLS reticulocyte count (30300) | 14 |
| Immune system | monocyte count (30130), neutrophil count (30140), eosinophil count (30150), lymphocyte % (30180), monocyte % (30190), neutrophil % (30200), eosinophil % (30210), basophil % (30220), C-reactive protein (30710) | 9 |
| Kidney | microalbumin in urine (30500), creatinine in urine (30510), potassium in urine (30520), sodium in urine (30530) | 4 |
| Liver | direct bilirubin (30660), total protein (30860) | 2 |
| Lipids | apolipoprotein A (30630), apolipoprotein B (30640), lipoprotein(a) (30790) | 3 |
| Lung | peak expiratory flow (3064) | 1 |
| Circulatory system | pulse rate (102), diastolic blood pressure (4079), pulse wave reflection index (4195), pulse wave peak-to-peak time (4196), position of pulse wave notch (4199), position of pulse wave shoulder (4200), arterial stiffness index (21021) | 7 |
| Glucose, muscle, nervous system, skeleton | – (see 2.3) | 0 |

### 2.3 Excluded by the rule
- **No unambiguous organ:** alkaline phosphatase (30610; liver and bone), calcium (30680; bone, kidney, parathyroid), vitamin D (30890; diet, sunlight), IGF-1 (30770; already used as a control for growth in the study), SHBG (30830) and testosterone (30850; sex-specific).
- **Duplicates under rule 5:** fluid intelligence online (20191; quantity already in the study through 20016), hand grip strength left (46; right, 47, in the study), heel BMD fields (78, 4105, 4106, 4124, 4125; eBMD in the study), FEV1/FVC "best measure" and "predicted" (20150, 20151, 20153, 20154), pulse rate from the arterial stiffness device (4194; duplicate of 102).
- **Category Anthropometry** (rule 3): all body size and impedance fields.
- No further cognitive trait meets the rule. The nervous system therefore keeps two continuous traits, complemented by the 22 nervous-system diagnoses of PRAEREG_diagnosen.md.

### 2.4 Ear and eye (diagnoses)
Genebass contains no continuous hearing or vision traits. Two new organs are therefore added, with genes assigned as before (fraction of the HPO terms of all OMIM diseases of the gene that lie in the subtree ≥ 0.2):
- **Ear:** HPO subtree HP:0000598 (Abnormality of the ear). Diagnoses (ICD-10 first occurrence): **H90** (conductive and sensorineural hearing loss), **H91** (other hearing loss).
- **Eye:** HPO subtree HP:0000478 (Abnormality of the eye). Diagnoses: **H35** (other retinal disorders, including hereditary retinal dystrophy, H35.5), **H54** (blindness and low vision).

The organ fractions of the original 11 organs are unchanged. The gene universe for ear and eye comprises all recessive genes with an organ profile (≥ 3 HPO terms), including genes not assigned to any of the 11 organs, because many genes of nonsyndromic deafness or retinal dystrophy belong to none of them.

## 3. Tests

**T22.1 (primary): organ-matched enrichment in the 40 new continuous traits.**
Genes as in script 52 (assigned to at least one of the 11 organs). Model as in script 52, restricted to the 40 new traits and pLoF:
*z*²~gt~ (capped at 50) = *a*~g~ + *b*~t~ + δ·*x*~gt~ + *e*~gt~, with *x*~gt~ = 1 if trait *t* belongs to an organ of gene *g*.
P value: permutation of the organ-label sets between genes (B = 1,000), one-sided.
**Success:** δ > 0 and P < 0.05.
Also reported: 95% CI (cluster-robust by gene) with Wald P, permutation within strata (LOEUF decile × coding-length quintile × carrier-number quintile), missense, synonymous (negative control), each organ separately (descriptive).

**T22.2 (primary): ear and eye.**
Matrix: signed burden *z* (positive = more diagnoses in carriers, |*z*| ≤ √50) for all genes of the universe (2.4) × the four new diagnoses and the 122 diagnoses of PRAEREG_diagnosen.md. Gene and diagnosis effects as fixed effects (as in script 52). For each of the two organs: δ = mean excess of *z* in the pairs (gene of the organ × diagnosis of the organ), permutation of organ membership between genes (B = 10,000), one-sided.
**Success:** for each organ δ > 0 and P < 0.025 (Bonferroni for two organs), pLoF. Missense and synonymous are also reported (synonymous as negative control).
Expectation, recorded in advance: the diagnoses are rare and unspecific (for example age-related hearing loss, macular degeneration), and power is low. A negative result will be reported.

**T22.3 (secondary, no success criterion): overall picture.** Model as T22.1 across all 31 + 40 traits; pLoF, missense, synonymous.

**Not part of this prespecification:** new direction terms for test 2 (direction). Test 2 remains restricted to the 31 traits.

## 4. Analysis and reporting
Download: script `55a_download_revision_traits.py`; analysis: script `55_trait_extension.py`. Results will be reported in the manuscript regardless of outcome (Results, section on organ-matched enrichment, and the results table). Deviations from this document will be named as such.
