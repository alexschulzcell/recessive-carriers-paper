# Pre-specification documents

For each confirmatory analysis, the hypothesis, data, test statistic and success criterion were written down before the
result was computed. The German originals are kept here **byte for byte unchanged**; their SHA-256 checksums are listed
in Dataset S1 (sheet S1l) of the Brief Report and in `tables/Table_S2_Pre_specification_documents.tsv`. The English translations in `english/` are for reading; only the originals count.
The documents have no external time stamp, so the paper calls these analyses pre-specified rather than pre-registered.
The documents for FinnGen, BioBank Japan and the trait extension were committed to this repository before any of their
data were downloaded.

| Date | Original | Topic | Analyses in this repository | Section of the paper |
|---|---|---|---|---|
| 2026-10-19 | `PRAEREG_mechanismus.md` | Mechanism classes across organs (secreted vs catabolic genes) | `workflow/08_cell_type_specificity/06_mechanism_classes.py`, `07_mechanism_classes_skeletal.py` | Table S3 |
| 2026-10-19 | `PRAEREG_hauptprodukt.md` | Genes of the organ's main product (definitions W1–W3) | `workflow/08_cell_type_specificity/01_main_product_genes.py` | Cell-type specificity |
| 2026-10-19 | `PRAEREG_stufe9.md` | Cell type of the main product (W4), population level, dominance coefficient *h* | `08_cell_type_specificity/03_main_product_cell_type.py`, `10_skeletal_example/11_population_impact.py`, `07_effect_size/03_dominance_coefficient.py` | Cell-type specificity; size of carrier effects |
| 2026-10-19 | `PRAEREG_vorzeichen.md` | Direction tests T10-1 to T10-8 | `workflow/04_direction_test/`, `05_replication/03_genes_and_health_direction.py`, `04_direction_variant_level.py` | Test 2; replication |
| 2026-10-20 | `PRAEREG_gnomad.md` | Specificity and constraint; direction × specificity in Genes & Health | `08_cell_type_specificity/08_specificity_and_constraint.py`, `05_specificity_and_direction_genes_and_health.py` | Figures 5D, S3C |
| 2026-10-20 | `PRAEREG_maus.md` | Heterozygous knockout mice | `07_effect_size/07_mouse_knockouts.py` | Figure S3A |
| 2026-10-20 | `PRAEREG_diagnosen.md` | ICD-10 diagnoses | `07_effect_size/06_diagnoses.py` | Figure S3B |
| 2026-10-20 | `PRAEREG_hefe.md` | Yeast heterozygous and homozygous deletion strains | `workflow/09_yeast/` | Yeast; Figure S5 |
| 2026-10-20 | `PRAEREG_alphamissense.md` | Variant damage (AlphaMissense) | `workflow/06_variant_damage/` | Figure 4 |
| 2026-10-20 | `PRAEREG_stufe19.md` (excerpt) | Gene-level consistency between cohorts (P2) and between yeast and human (P3) | `05_replication/09_gene_level_consistency.py` | Figures 3E, S5F |
| 2026-10-28 | `PRAEREG_finngen.md` | Replication in FinnGen, tests F1–F8 | `05_replication/07_finngen_biobank_japan.py` | Replication |
| 2026-10-28 | `PRAEREG_bbj.md` | Replication in BioBank Japan, tests B1–B8, X1, X2 | `05_replication/07_finngen_biobank_japan.py`, `08_finngen_vs_biobank_japan.py` | Replication |
| 2026-12-01 | `PRAEREG_revision.md` | 40 traits selected by a rule; ear and eye diagnoses (T22.1–T22.3) | `03_organ_matched_test/06_additional_traits.py` | Test 1 |
| 2026-12-15 | `PRAEREG_h2.md` | Dominance coefficient *h* beyond height (Brief Report) | `07_effect_size/09_h_beyond_height.py`, `data/h_beyond_height/` | Brief Report, Fig. 1B and text |

`PRAEREG_stufe19.md` is an excerpt limited to the two tests used in the paper; Table S2 gives the checksum of the complete
original. `recorded_prediction/ATLAS_VORHERSAGE_2026-10-20.tsv` is the prediction of the direction of 5,986 gene–trait
pairs, written and hashed on October 20, 2026, before the FinnGen and BioBank Japan data were downloaded (Supplemental
Table S11 shows it with English column names).

## Terms used in the documents

The documents were written before the paper and use shorthand that the paper no longer uses:

| In the documents | In the paper |
|---|---|
| organ diagonal, diagonal test | enrichment of associations in organ-matched gene–trait pairs (test 1) |
| directed diagonal, gene-specific direction (T10-7) | direction test (test 2) |
| cell (gene × trait cell) | gene–trait pair |
| *d*<sub>z</sub> | standardized permutation statistic *Z*<sub>perm</sub> |
| producer cell, main-product rule | cell type that makes the organ's main product; genes of the main product |
| frozen prediction | prediction recorded on October 20, 2026 |
| `work/NN_*`, script NN | analysis scripts with the numbers of version 2.0.0 of this repository; `docs/script_renaming.tsv` maps each number to its current path |
