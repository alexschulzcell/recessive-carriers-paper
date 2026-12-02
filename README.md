# Heterozygous carriers of damaging variants in recessive disease genes show small trait differences that resemble the corresponding disease

Code and data for the paper by **Alexander Zentgraf**, the **Genes & Health Research Team** and **Christian T. Thiel**
(Institute of Human Genetics, Universitätsklinikum Erlangen, Friedrich-Alexander-Universität Erlangen-Nürnberg).
The paper is under review; this repository will link to it once it is published.

## What the paper shows

Carriers of one damaged copy of a recessive disease gene are usually considered unaffected. Carriers in genes of
recessive skeletal dysplasias, for example, were nevertheless slightly shorter in UK Biobank, while their cholesterol did
not differ. Across 2,470 genes that cause only recessive disease, carriers differed from noncarriers mainly in traits of
the organs affected by their gene's disease, and in the direction of the disease: carriers in genes of tall-stature
disorders were taller, carriers in genes of short-stature disorders shorter. The direction replicated in Genes & Health,
FinnGen and BioBank Japan with tests written down in advance. For height, one damaged copy has about 1% of the effect of
two. All analyses use **public summary statistics**; no individual-level data were used.

## Repository layout

```
workflow/                 the analysis, one folder per section of the paper
  01_download/              downloads of the public inputs
  02_gene_sets/             recessive gene set, gene annotation, carrier numbers, published gene lists
  03_organ_matched_test/    test 1: stronger associations in traits of the affected organs
  04_direction_test/        test 2: associations in the direction of the disease
  05_replication/           Genes & Health, FinnGen, BioBank Japan, FinMetSeq, exome-chip consortia
  06_variant_damage/        more damaging variants, stronger effects (AlphaMissense)
  07_effect_size/           dominance coefficient h, power, diagnoses, mice
  08_cell_type_specificity/ genes of the organ's main product
  09_yeast/                 heterozygous and homozygous deletion strains in yeast
  10_skeletal_example/      recessive skeletal dysplasia genes and height
  11_supplemental_tables/   supplemental tables of the paper
  run_all.sh                runs everything in the order of the dependencies
src/rcarriers/            shared code: paths, definitions, direction map, regression models, replication tests
figures/                  one script per figure; main/ and supplemental/ (PDF, PNG), source_data/ (values shown)
tables/                   Supplemental Tables S1-S14 as written by the workflow; first_submission/ (starting point of S2, S3)
prespecification/         pre-specification documents (German originals, English translations) and the recorded prediction
data/                     description and checksums of the raw inputs, and the small inputs shipped with the repository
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
   bash figures/make_figures.sh
   ```
   The workflow rewrites `tables/` and the figure scripts rewrite `figures/`; `git diff` then shows any difference from
   the published versions.

Permutation tests use a fixed random seed per script, so the results are deterministic. A complete run from the raw
inputs reproduced every number reported in the paper.

## Where each figure and table comes from

Script paths are relative to `workflow/`. Every figure script lists the result files it reads in its first lines.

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
failed, are listed in Supplemental Table S3.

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
