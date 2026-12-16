#!/usr/bin/env bash
# Runs the whole analysis, from the raw inputs to the results behind every figure and table of the paper.
#
# Usage (from the repository root):
#   export RC_DATA_DIR=/path/to/raw-data        # layout: see data/README.md
#   export RC_RESULTS_DIR=/path/to/results      # results, logs and intermediate files go here
#   bash workflow/run_all.sh [--download]
#
#   --download  first downloads the Genebass results and the AstraZeneca PheWAS portal through their public APIs (takes
#               hours). Reference files and replication cohorts are downloaded with workflow/01_download/01_reference_files.sh,
#               08_replication_cohorts.sh, 09_finngen.py and 10_biobank_japan.py; files that have to be obtained by hand
#               are listed in data/README.md.
#
# Results are written to $RC_RESULTS_DIR/<section>/ and the printed output of every script to
# $RC_RESULTS_DIR/<section>/logs/<script>.log. The whole run takes about two hours on a laptop.
#
# The scripts run in the order of their dependencies, which is not always the order of the folders: for example, the
# gene classes of the skeletal example (10_skeletal_example/06_matrix_genes.py) are used by the replication analyses,
# and the gene x organ units of 08_cell_type_specificity are used to estimate the dominance coefficient h.
set -eu
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO/workflow"
: "${RC_DATA_DIR:=$REPO/data/raw}"
: "${RC_RESULTS_DIR:=$REPO/results}"
export RC_DATA_DIR RC_RESULTS_DIR
export PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}"   # shared code (package rcarriers)
PY=${PYTHON:-python}

# run <section/script> [args]   (log: $RC_RESULTS_DIR/<section>/logs/<script><LOG_SUFFIX>.log)
run() {
  local s=$1; shift
  local dir="$RC_RESULTS_DIR/$(dirname "$s")/logs"
  mkdir -p "$dir"
  local log="$dir/$(basename "${s%.py}")${LOG_SUFFIX:-}.log"
  echo "== $(date +%T) $s $*"
  "$PY" "$s" "$@" > "$log" 2>&1 || { echo "ERROR in $s (see $log)"; tail -5 "$log"; exit 1; }
}

if [ "${1:-}" = "--download" ]; then
  run 01_download/02_genebass_skeletal_traits.py
  run 01_download/03_genebass_organ_traits.py
  run 01_download/04_genebass_icd10_diagnoses.py
  run 01_download/07_azphewas.py
fi

# --- gene sets and gene annotation
run 02_gene_sets/01_skeletal_nosology.py
run 02_gene_sets/02_gene_annotation.py
if [ "${1:-}" = "--download" ]; then
  run 01_download/05_genebass_variant_qc.py          # needs the gene annotation
  run 01_download/06_genebass_additional_traits.py
fi
run 02_gene_sets/03_rare_variant_carriers.py

# --- skeletal example, part 1 (gene classes and s_het are used by later sections)
run 10_skeletal_example/01_height_enrichment.py 10
run 10_skeletal_example/02_height_robustness.py
run 10_skeletal_example/03_height_sensitivity.py
run 10_skeletal_example/04_gene_by_trait_table.py
run 10_skeletal_example/05_enzymes.py
run 10_skeletal_example/06_matrix_genes.py
run 10_skeletal_example/07_selection_against_heterozygotes.py
run 10_skeletal_example/08_new_dysplasia_genes.py
LOG_SUFFIX=_omim run 10_skeletal_example/08_new_dysplasia_genes.py omim

# --- test 1: organ-matched associations (gene x trait matrix; organ assignment of all recessive genes)
run 03_organ_matched_test/01_gene_trait_matrix.py
run 10_skeletal_example/09_mouse_body_length.py
run 10_skeletal_example/10_leg_length_and_igf1.py
run 05_replication/06_non_european_ancestry.py
run 08_cell_type_specificity/09_carrier_effects_and_selection.py
run 03_organ_matched_test/03_enrichment_sources_of_bias.py
run 03_organ_matched_test/04_enrichment_without_chip_genes.py

# --- genes specific to the organ's main product
run 08_cell_type_specificity/06_mechanism_classes.py
run 08_cell_type_specificity/07_mechanism_classes_skeletal.py
run 08_cell_type_specificity/01_main_product_genes.py
run 08_cell_type_specificity/02_main_product_confounders.py

# --- replication without UK Biobank (undirected)
run 05_replication/05_exome_chip.py
run 05_replication/01_independent_cohorts.py
run 05_replication/02_genes_and_health_burden.py
run 08_cell_type_specificity/03_main_product_cell_type.py
run 10_skeletal_example/11_population_impact.py

# --- dominance coefficient h
run 07_effect_size/01_patient_values.py
run 07_effect_size/02_patient_values_scale.py
run 07_effect_size/03_dominance_coefficient.py
run 07_effect_size/04_dominance_coefficient_height.py
run 07_effect_size/09_h_beyond_height.py              # PNAS Brief Report: h beyond height (PRAEREG_h2)

# --- test 2: direction of the disease, and its replication
run 04_direction_test/01_direction_by_organ.py
run 04_direction_test/02_direction_by_organ_post_hoc.py
run 04_direction_test/03_direction_by_gene.py
run 05_replication/03_genes_and_health_direction.py
run 08_cell_type_specificity/08_specificity_and_constraint.py
run 05_replication/04_direction_variant_level.py
run 07_effect_size/05_carrier_atlas_and_power.py
run 08_cell_type_specificity/04_specificity_and_direction.py
run 08_cell_type_specificity/05_specificity_and_direction_genes_and_health.py

# --- mice, diagnoses, yeast
run 07_effect_size/07_mouse_knockouts.py
run 07_effect_size/08_mouse_knockouts_continuous.py
run 07_effect_size/06_diagnoses.py
run 09_yeast/01_hoepfner.py
run 09_yeast/02_hoepfner_batch_control.py
run 09_yeast/03_hoepfner_conservative_h.py
run 09_yeast/04_hillenmeyer.py
run 09_yeast/05_hillenmeyer_day_control.py

# --- variant damage, gene-level consistency, clonal hematopoiesis
run 06_variant_damage/01_alphamissense_replication_cohorts.py
run 06_variant_damage/02_alphamissense_uk_biobank.py
run 05_replication/09_gene_level_consistency.py
run 03_organ_matched_test/05_clonal_hematopoiesis_both_tests.py

# --- FinnGen and BioBank Japan
LOG_SUFFIX=_finngen run 05_replication/07_finngen_biobank_japan.py FG
LOG_SUFFIX=_biobank_japan run 05_replication/07_finngen_biobank_japan.py BBJ
run 05_replication/08_finngen_vs_biobank_japan.py

# --- regression models of both tests, published gene lists, additional traits (added after the first review)
run 03_organ_matched_test/02_enrichment_models.py
run 04_direction_test/04_direction_models.py
run 04_direction_test/05_traits_with_both_directions.py
run 02_gene_sets/04_published_gene_lists.py
run 03_organ_matched_test/06_additional_traits.py

# --- supplemental tables
run 11_supplemental_tables/01_definition_tables.py
run 11_supplemental_tables/02_tables_of_first_submission.py
run 11_supplemental_tables/03_gene_table.py
run 11_supplemental_tables/04_association_table.py
run 11_supplemental_tables/05_replication_gene_table.py
run 11_supplemental_tables/06_tables_of_the_paper.py      # writes tables/ of the repository
# Datasets S1 and S2 of the Brief Report need the figure source data: run figures/brief_report/make_brief_report.sh
echo "== $(date +%T) done"
