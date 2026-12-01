"""Dose curve within carriers: AlphaMissense pathogenicity versus carrier effect in independent cohorts.

Pre-specified test (PRAEREG_alphamissense.md, tests T17-1 to T17-3). Uses the variant-level summary statistics of the
independent cohorts of `05_replication/01_independent_cohorts.py` (Genes & Health, FinMetSeq, exome-chip consortia) and the gene-specific expected
directions of `04_direction_test/03_direction_by_gene.py` (direction_map.py). T17-1: within cohort x gene x trait pairs, does the directional effect d
rise with the AlphaMissense score? T17-2: AlphaMissense classes and pathogen versus benign within cell. T17-3: negative
control with direction maps permuted between genes. See alphamissense_dose.py for the method.

Inputs: replication cohorts and annotation as in `05_replication/01_independent_cohorts.py` (replication_tests.py), HPO direction map inputs
(direction_map.py), config.ALPHAMISSENSE_DIR/AlphaMissense_{hg19,hg38}.tsv.gz.
Outputs: cache("alphamissense")/alphamissense_variants.tsv.gz (variant table; reused if present),
06_variant_damage/alphamissense_replication_cohorts.tsv.
Call: python workflow/06_variant_damage/01_alphamissense_replication_cohorts.py
"""
import numpy as np
import pandas as pd

from rcarriers import alphamissense_dose as amd
from rcarriers import config
from rcarriers import direction_map
from rcarriers import replication_tests

annotation = replication_tests.VariantAnnotation()
sources = replication_tests.independent_cohort_sources()
dm = direction_map.build_direction_map()
rng = np.random.default_rng(42)

X = amd.load_variant_table(config.cache("alphamissense") / "alphamissense_variants.tsv.gz",
                           sources=sources, builds=["hg19", "hg38"], annotation=annotation, directions=dm.directions,
                           traits=dm.traits, alphamissense_dir=config.ALPHAMISSENSE_DIR)
X, MS = amd.orient(X)
rows, MS = amd.dose_tests(X, MS, rng, dm.directions)
pd.DataFrame(rows).to_csv(config.results("06_variant_damage/alphamissense_replication_cohorts.tsv"), sep="\t", index=False, float_format="%.4f")
