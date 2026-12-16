# Pre-specified: dominance coefficient *h* beyond height (PNAS, variant H2)

English translation of `PRAEREG_h2.md`; the German original is authoritative. File and script names refer to the
working folder of the analysis; in this repository, the selected pairs and the released patient values are in
`data/h_beyond_height/` and the evaluation is `workflow/07_effect_size/09_h_beyond_height.py`.

**Specified on December 15, 2026, before the first reading of the first study pair.**
At this time, search and prefilter were complete (stage 24, December 15, 2026). They contain no patient values that had
been read. No carrier effect of the selected pairs had been looked at. The discarded values of stage 23 are not used.
Basis: concept `Submission_PNAS/01_KONZEPT_H_ORGANE.md` (approved by A.Z. on December 15, 2026), set-up of stage 24
(`PRAEREG_stufe24.md`, `PLAN_STUFE24.md`; not frozen, replaced by this document).

## 1 Question
Do heterozygous carriers show a small positive fraction of the patient effect (*h* = β_het/β_hom > 0) also beyond
height? Is it smaller than one half (*h* < 0.5)? Is it similar in all organs?

## 2 Pairs (blind to carrier effects)
- Starting set: 1,172 pairs from stage 24 (recessive gene with an expected direction according to HPO, ≥ 10 pLoF
  carriers in Genebass, 13 traits).
- Rule (`10_h2_auswahl.py`): only pairs with prefilter result "continue". For each trait, the **8 pairs with the most
  articles with a hit** are taken; ties: more carriers, then gene symbol. Total cholesterol only for genes without an LDL
  pair (it therefore drops out entirely).
- Result: **96 pairs in 70 genes, 12 traits, 6 organs** (blood: Hb, MCV; bone: eBMD; liver: albumin, bilirubin; lipids:
  HDL, LDL, TG; lung: FEV1, FVC; kidney: phosphate, urate). File `daten/h2_paare.tsv`.
- All 96 pairs are read. Reading does not stop when a result has been reached.

## 3 Procedure
| Step | How |
|---|---|
| Packages | `14_h2_pakete.py erst`: 12 packages of 8 pairs, sorted by gene |
| First reading | one **Sonnet reader** (subagent) per package, at most 3 at a time. It reads only the excerpt file and the cached full texts and follows `anleitung/LESEANLEITUNG.md` (version 3, as validated; only change: path of the excerpt files). Output `daten/lesung/h2_erst/paketN.jsonl` |
| Second reading | `14_h2_pakete.py zweit`: all "found" + 10% of "nothing found" (at least 2), new order; separate Sonnet readers without access to the first reading. Output `daten/lesung/h2_zweit/` |
| Check | `05_pruefen.py h2_erst h2_zweit`: quotation verbatim, numbers in the cited lines, conversion, traffic light, comparison of the readings |
| Authors | A.Z. checks against the text all pairs with a red or yellow light or a discrepant second reading, plus 10% of the green ones. Changes only for reading errors, each with a reason in `daten/h2_korrekturen.tsv`. If readings differ, the authors decide which one follows the rules |
| Calculation | `16_h2_auswertung.py <released.tsv>`, **exactly once** |

Deviation from the concept: one `claude -p` call per pair had been planned. This computer has neither the Claude CLI nor
an API key. Sonnet subagents therefore read in packages. This is exactly how the reading instruction was validated.

## 4 Rules for patient values
As in `LESEANLEITUNG.md`: patients with biallelic variants in exactly this gene; ≥ 3 patients with a measured value; one
study per pair (the one with the most untreated values); all patients with a measured value; first time point; every
number with file, line number and verbatim quotation; only freely accessible full texts (PMC) and PubMed abstracts;
never estimate.

## 5 Conversion and calculation
Unchanged from stage 24 (`umrechnung.py`, `06_auswertung.py`):
- β_hom in SD: (a) SDS/z of the study, (b) control group of the study, (b2) percent predicted for lung function,
  (c) UKB adults, (d) children, reference range of the study, (e) UKB, labeled `UKB_Kind`. For bone density only (a)/(b);
  triglycerides, bilirubin and urate log-normal; |SDS| ≤ 8.
- β_het: AstraZeneca PTV (European), otherwise Genebass sign(β)·z/√carriers × 0.767.
- *h* = β_het/β_hom, truncated to [−2, 2]; only pairs with |β_hom| ≥ 0.5; SE = 1/(√carriers·|β_hom|); one value per gene
  (1/SE² mean).
- Main analysis: `treated = no` and `acute = no`.

## 6 Tests
- **H.1 (primary):** weighted signed-rank test, weight 1/SE, 100,000 sign flips, one-sided *h* > 0. **Success: P < 0.05.**
  Not testable with fewer than 20 genes.
- **H.2:** the same test for 0.5 − *h* > 0.
- **H.3 (descriptive):** weighted mean per organ with 95% CI (bootstrap over genes, from 3 genes); Cochran's Q across
  organs.
- Always reported: unweighted Wilcoxon test; weighted mean with CI; median (IQR).
- Sensitivity: without the 2 most influential genes; weight per gene ≤ 10%; adults only; without `UKB_Kind`; without
  capped SDS; AZ only; Genebass only; only agreeing readings; including treated/acute values.
- **Fig. 1B:** for each organ, the pair with the largest weight (most precise pair), not the one with the largest effect.

**Simulation** (`16_h2_auswertung.py --simulation`, carrier numbers of the H2 genes): type I error 4.6% (20 genes) and
6.0% (30 genes). Power at *h* = 1%: 81% (20 genes), 87% (25), 92% (30), 98% (40); at *h* = 2% and 20 genes 98%.

## 7 Validation of the reading instruction (before this specification, height pairs of stage 9 only)
- Run 1 (30 pairs): 23 found; |SDS − gold value| ≤ 0.5 in 17; median deviation 0.03 SD.
- Run 2 (22 pairs): 20 found; |SDS − gold value| ≤ 0.5 in 13; median deviation 0.20 SD.
- Deviations arose mainly from a different choice of study, hardly from reading errors.

## 8 Consequences
- H.1 met: the statement "carriers show a small fraction of the patient effect also beyond height" is permitted, with
  estimate and CI.
- H.1 not met: the statement on *h* remains limited to height. The result is reported nevertheless.
- All 96 pairs go into the Supplementary Dataset with status, source (PMID/PMCID), location and verbatim quotation,
  including "nothing found".

## 9 Checksums (SHA-256)
See the German original; the checksums refer to files of the working folder.
