# Human carriers of recessive disease variants show a faint version of the disease

Code and data for the Brief Report by **Alexander Zentgraf**, the **Genes & Health Research Team** and **Christian T. Thiel**
(Institute of Human Genetics, Universitätsklinikum Erlangen, Friedrich-Alexander-Universität Erlangen-Nürnberg).
The paper is under review; this repository will link to it once it is published.

## What the paper shows

Carriers of one damaged copy of a recessive disease gene are considered unaffected. In UK Biobank, carriers of
loss-of-function variants in *SLC22A12*, the gene of renal hypouricemia, had lower serum urate than noncarriers, as
patients do, but the difference was much smaller. Across 1,830 recessive disease genes, carrier associations had the
direction of the trait change in the corresponding disease: carriers in genes of tall-stature disorders were taller,
carriers in genes of short-stature disorders shorter. Associations were strongest in traits of the organ systems that the
disease affects, increased with predicted variant damage, and the direction was replicated in Genes & Health, FinnGen
and BioBank Japan. The typical carrier effect was about 1% of the patient effect. All analyses use **public summary
statistics**; no individual-level data were used.

| | |
|---|---|
| ![Fig. 1](figures/brief_report/fig1.png) | ![Fig. 2](figures/brief_report/fig2.png) |
| **Fig. 1** Carriers show a faint version of the disease | **Fig. 2** The pattern holds across recessive disease genes |

## Where each number of the paper comes from

Script paths are relative to `workflow/`. The figure scripts list the result files they read in their first lines.

| In the paper | Analysis | Figure or dataset script |
|---|---|---|
| Fig. 1A: share of people who carry a pLoF variant | `02_gene_sets/03_rare_variant_carriers.py`, `04_published_gene_lists.py` | `figures/brief_report/fig1.py` |
| Fig. 1B: carriers and patients, 118 pairs | `07_effect_size/01`–`03` (literature values), `09_h_beyond_height.py`; `11_supplemental_tables/04_association_table.py` | `figures/brief_report/fig1.py` |
| Fig. 1C: *h* for height, 40 genes | `07_effect_size/04_dominance_coefficient_height.py` | `figures/brief_report/fig1.py` |
| *h* beyond height (text) | `07_effect_size/09_h_beyond_height.py` with `data/h_beyond_height/` | – |
| Fig. 2A: organ-matched associations | `03_organ_matched_test/01_gene_trait_matrix.py`, `02_enrichment_models.py` | `figures/brief_report/fig2.py` |
| Fig. 2B: direction of the disease | `04_direction_test/03`–`05` | `figures/brief_report/fig2.py` |
| Fig. 2C: variant damage | `06_variant_damage/02_alphamissense_uk_biobank.py` | `figures/brief_report/fig2.py` |
| Fig. 2D: replication | `05_replication/03`, `07`, `08` | `figures/brief_report/fig2.py` |
| Datasets S1 and S2 | all of the above | `11_supplemental_tables/07_brief_report_datasets.py` → `datasets/` |
| Dataset S3: all associations | `11_supplemental_tables/04_association_table.py` | `tables/Table_S14_Associations.tsv.gz` |

The SI Appendix describes the methods in detail. The repository also contains the analyses of an earlier, longer
version of the paper (cell-type specificity, yeast, mice, the skeleton in detail); they are listed at the end and are not
needed for the Brief Report.

## Repository layout

```
workflow/                 the analysis, one folder per topic
  01_download/              downloads of the public inputs
  02_gene_sets/             recessive gene set, gene annotation, carrier numbers, published gene lists
  03_organ_matched_test/    associations are stronger in traits of the affected organ systems
  04_direction_test/        associations have the direction of the disease
  05_replication/           Genes & Health, FinnGen, BioBank Japan (and further cohorts of the earlier version)
  06_variant_damage/        more damaging variants, stronger effects (AlphaMissense)
  07_effect_size/           dominance coefficient h for height and beyond height (and diagnoses, mice)
  08_cell_type_specificity/ earlier version only: genes of the organ's main product
  09_yeast/                 earlier version only: yeast deletion strains
  10_skeletal_example/      earlier version only: skeletal dysplasia genes and height (some outputs are inputs of 05)
  11_supplemental_tables/   tables and the datasets of the Brief Report
  run_all.sh                runs everything in the order of the dependencies
src/rcarriers/            shared code: paths, definitions, direction map, regression models, replication tests
figures/brief_report/     Figs. 1 and 2 of the Brief Report (scripts, PDF, PNG, source data)
figures/                  figures of the earlier version (fig1-6, figS1-S6)
datasets/                 Datasets S1 and S2 of the Brief Report
data/                     description and checksums of the raw inputs; small inputs shipped with the repository,
                          including the literature readings for h beyond height (data/h_beyond_height/)
tables/                   tables written by the workflow (Dataset S1 is built from them)
prespecification/         pre-specification documents (German originals, English translations)
docs/                     mapping of the script numbers of earlier versions to the current paths
```

Each script starts with a short description of its question, inputs and outputs. Results go to one folder per section
(`$RC_RESULTS_DIR/03_organ_matched_test/...`), and the printed output of each script to `logs/` in that folder.

## Reproducing the results

1. Install Python 3.12 and the packages in `requirements.txt` (`pip install -r requirements.txt`), then the shared code
   with `pip install -e .` (or set `PYTHONPATH=src`). The shell scripts need Bash (on Windows, Git Bash works) and `curl`.
2. Download the raw inputs into one folder as described in [`data/README.md`](data/README.md) and check them against
   `data/SHA256SUMS.txt`.
3. Run the analysis and draw the figures:
   ```bash
   export RC_DATA_DIR=/path/to/raw-data        # folder with the raw inputs
   export RC_RESULTS_DIR=/path/to/results      # results and logs are written here
   bash workflow/run_all.sh                    # about two hours on a laptop
   bash figures/brief_report/make_brief_report.sh   # Figs. 1 and 2 and Datasets S1, S2 of the Brief Report
   bash figures/make_figures.sh                # figures of the earlier version (optional)
   ```
   The workflow rewrites `tables/` and the figure scripts rewrite `figures/`; `git diff` then shows any difference from
   the published versions.

Permutation tests use a fixed random seed per script, so the results are deterministic. A complete run from the raw
inputs reproduced every number reported in the paper.

## Figures and tables of the earlier version

The earlier, longer version of the paper (AJHG resubmission, December 2026; git tag `ajhg-2026-12`) had six main and six
supplemental figures and fourteen supplemental tables. Their scripts are kept here unchanged.

| In the paper | Scripts | Figure script |
|---|---|---|
| Figure 1: organ-matched associations (test 1) | `03_organ_matched_test/01_gene_trait_matrix.py`, `02_enrichment_models.py`, `03_enrichment_sources_of_bias.py`, `06_additional_traits.py` | `figures/fig1.py` |
| Figure 2: direction of the disease (test 2), *NPR3* | `04_direction_test/03_direction_by_gene.py`, `04_direction_models.py`, `05_traits_with_both_directions.py`; `07_effect_size/03_dominance_coefficient.py` | `figures/fig2.py` |
| Figure 3: replication | `05_replication/01`–`09`; `10_skeletal_example/01_height_enrichment.py`; `07_effect_size/05_carrier_atlas_and_power.py` | `figures/fig3.py` |
| Figure 4: variant damage, dominance coefficient *h* | `06_variant_damage/01_alphamissense_replication_cohorts.py`, `02_alphamissense_uk_biobank.py`; `07_effect_size/04_dominance_coefficient_height.py` | `figures/fig4.py` |
| Figure 5: cell type of the main product, yeast | `08_cell_type_specificity/01`–`05`; `05_replication/02_genes_and_health_burden.py`; `09_yeast/01_hoepfner.py` | `figures/fig5.py` |
| Figure 6: skeletal dysplasia genes and height | `10_skeletal_example/01`, `04`, `06`, `07`, `10`; `05_replication/05_exome_chip.py` | `figures/fig6.py` |
| Figure S1: organ-level direction test | `04_direction_test/01_direction_by_organ.py`, `02_direction_by_organ_post_hoc.py` | `figures/figS1.py` |
| Figure S2: *h* in detail | `07_effect_size/01`–`04` | `figures/figS2.py` |
| Figure S3: mice, diagnoses, constraint | `07_effect_size/06_diagnoses.py`, `07_mouse_knockouts.py`; `08_cell_type_specificity/08_specificity_and_constraint.py` | `figures/figS3.py` |
| Figure S4: power | `07_effect_size/05_carrier_atlas_and_power.py` | `figures/figS4_S6.py` |
| Figure S5: yeast | `09_yeast/01`–`05`; `05_replication/09_gene_level_consistency.py` | `figures/figS5.py` |
| Figure S6: population level | `10_skeletal_example/11_population_impact.py` | `figures/figS4_S6.py` |
| Table 1: gene sets | `02_gene_sets/01_skeletal_nosology.py`, `02_gene_annotation.py`, `03_rare_variant_carriers.py` | – |
| Tables S1–S14 | written by `11_supplemental_tables/06_tables_of_the_paper.py` from the results above; gene table `03_gene_table.py`, associations `04_association_table.py`, definitions `01_definition_tables.py` | – |

## Pre-specification

The pre-specification documents, an index with dates, topics and the scripts that implement them, and a glossary of the
older terms used in them are in [`prespecification/`](prespecification/README.md). All tests, including those that
failed, are listed in Dataset S1 (sheet S1k) and in `tables/Table_S3_Test_register.tsv`.

## Data sources

UK Biobank gene-burden statistics (Genebass), AstraZeneca PheWAS portal, UK Biobank single-variant exome statistics
(Backman et al. 2021), Genes & Health, FinnGen, BioBank Japan, FinMetSeq, exome-chip consortia (GIANT, GLGC, Blood Cell
Consortium, CKDGen), gnomAD, OMIM via the Human Phenotype Ontology, the 2023 Nosology of Genetic Skeletal Disorders,
Human Protein Atlas, Gene Ontology, HGNC, RefSeq, AlphaMissense, GeneBayes, IMPC and MGI, Alliance of Genome Resources,
SGD, and the yeast screens of Hoepfner et al. 2014 and Hillenmeyer et al. 2008. We thank all participants and the teams
behind these resources. Each resource has its own terms of use; the tables here contain only aggregate statistics
derived from UK Biobank summary statistics and values from the literature. No values derived from Genes & Health,
FinnGen, BioBank Japan or AlphaMissense are redistributed; the code computes them from the public sources.

## Versions

- **3.0.0** (December 2026): version for the PNAS Brief Report. Figs. 1 and 2 of the Brief Report
  (`figures/brief_report/`), the pre-specified analysis of *h* beyond height (`workflow/07_effect_size/09_h_beyond_height.py`,
  `prespecification/PRAEREG_h2.md`, literature readings in `data/h_beyond_height/`) and Datasets S1 and S2 (`datasets/`).
  All other analyses and results are unchanged; the state before is tagged `ajhg-2026-12`.
- **2.1.1** (December 2026): final version for the resubmission. Carrier numbers are the expected number of people
  with at least one qualifying variant, N * (1 - exp(-m / N)), so that large missense and synonymous variant sets no longer
  exceed the number of participants; all scripts use the same carrier numbers. New title of the paper; two figure labels
  renamed. The main tests are unchanged; estimates that adjust for carrier number changed slightly.
- **2.1.0** (December 2026): version for the resubmission. Regression models for both main tests, stratified
  permutations, 40 traits added by a pre-specified rule, carrier numbers from rare variants, complete gene and
  association tables, and every figure drawn from the workflow results. The repository was reorganized by the sections
  of the paper; `docs/script_renaming.tsv` maps the earlier script numbers to the current paths.
- **2.0.0** (October 2026): version for the first submission, archived on Zenodo
  (https://doi.org/10.5281/zenodo.23759254). Its history was rewritten: the earliest commits contain only the
  pre-specification documents and the recorded prediction, unchanged and with their original commit dates.

## Licence and citation

Code (`workflow/`, `src/`, `figures/*.py`): MIT licence, see `LICENSE`. Figures, tables, documents and data
documentation: CC BY 4.0, see `LICENSE-DATA.md`. Please cite the paper (see `CITATION.cff`).
