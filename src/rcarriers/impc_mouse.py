"""Shared inputs of the IMPC mouse organ-matched enrichment analyses (`07_effect_size/07_mouse_knockouts.py` and `07_effect_size/08_mouse_knockouts_continuous.py`).

ORGAN_TO_MP is the pre-specified mapping of the organ systems to MP top-level systems.

Inputs in config.IMPC_RELEASE_DIR: statistical-results-ALL.csv.gz (IMPC release, one row per gene x zygosity x
parameter) and HMD_HumanPhenotype.rpt (MGI human-mouse orthologs).
"""
import numpy as np
import pandas as pd

from rcarriers import config

STATISTICAL_RESULTS = config.IMPC_RELEASE_DIR / "statistical-results-ALL.csv.gz"

# Pre-specified mapping of the organ systems to MP top-level systems (PRAEREG_maus.md). Used by both mouse analyses and
# read by `workflow/11_supplemental_tables/01_definition_tables.py` for the table of definitions.
ORGAN_TO_MP = {"blood": ["hematopoietic system phenotype"], "immune": ["immune system phenotype"],
               "kidney": ["renal/urinary system phenotype"], "liver": ["liver/biliary system phenotype"],
               "lipids": ["homeostasis/metabolism phenotype"], "glucose": ["homeostasis/metabolism phenotype"],
               "lung": ["respiratory system phenotype"], "muscle": ["muscle phenotype"],
               "nervous": ["nervous system phenotype", "behavior/neurological phenotype"],
               "skeletal": ["skeleton phenotype", "limbs/digits/tail phenotype", "growth/size/body region phenotype"],
               "circulatory": ["cardiovascular system phenotype"]}


def one_to_one_orthologs():
    """1:1 human-mouse orthologs (MGI HMD) with the human gene_id: columns human, mouse, gene_id, symbol."""
    H = pd.read_csv(config.IMPC_RELEASE_DIR / "HMD_HumanPhenotype.rpt", sep="\t", header=None, usecols=[0, 2],
                    names=["human", "mouse"], dtype=str).dropna()
    H = H[~H.human.duplicated(keep=False) & ~H.mouse.duplicated(keep=False)]
    A = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t", usecols=["gene_id", "symbol"]).drop_duplicates("symbol")
    return H.merge(A, left_on="human", right_on="symbol")


def organ_membership():
    """{gene_id: set of organs} of the recessive genes (organ fraction >= 0.2, as in `03_organ_matched_test/01_gene_trait_matrix.py`/`03_organ_matched_test/03_enrichment_sources_of_bias.py`)."""
    OF = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
    OF = OF[OF.frac >= 0.2]
    return OF.groupby("gene_id").organ.apply(set)


def organ_cell_mask(labels, systems, V, organ_to_mp):
    """Boolean genes x systems mask of the cells that match the organ labels of each gene (finite cells of V only).

    labels: one set of organs per row of V; systems: column names of V (MP top-level systems).
    """
    m = np.zeros(V.shape, bool)
    for i, organs in enumerate(labels):
        for o in organs:
            for s in organ_to_mp[o]:
                if s in systems:
                    m[i, systems.index(s)] = True
    return m & np.isfinite(V)
