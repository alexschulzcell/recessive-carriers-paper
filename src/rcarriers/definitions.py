"""Definitions shared by several analysis scripts: organ labels, their fixed order, and the recorded prediction.

Organ order
-----------
Several permutation analyses loop over organs and draw random permutations inside that loop. The p-values are only
reproducible if the organs are visited in the same order as in the original analysis. ORGAN_ORDER fixes that order;
it is used wherever a script sorts organ labels (``sort_organs`` and ``organ_sort_key``). It is deliberately not the
alphabetical order of the English labels.
"""
import hashlib

import pandas as pd

from rcarriers import config

# Organ systems in the order in which they are defined in `03_organ_matched_test/01_gene_trait_matrix.py` (HPO subtree per organ).
ORGAN_HPO_ROOTS = {
    "blood": ["HP:0001871"], "immune": ["HP:0002715"], "kidney": ["HP:0000077"], "liver": ["HP:0001392"],
    "lipids": ["HP:0003119"], "glucose": ["HP:0011014"], "lung": ["HP:0002086"], "muscle": ["HP:0003011"],
    "nervous": ["HP:0000707"], "skeletal": ["HP:0000924"], "circulatory": ["HP:0001626"],
}
# Traits of each organ (a priori pairs, `03_organ_matched_test/01_gene_trait_matrix.py`).
ORGAN_TRAITS = {
    "blood": ["hb", "mcv", "rbc", "plt"], "immune": ["wbc", "lymph"], "kidney": ["creat", "cysc", "urate", "urea", "phosphate"],
    "liver": ["alt", "ast", "ggt", "bili", "albumin"], "lipids": ["ldl", "hdl", "tg", "chol"], "glucose": ["glucose", "hba1c"],
    "lung": ["fev1", "fvc"], "muscle": ["grip"], "nervous": ["fluidint", "reaction"], "skeletal": ["height", "sitheight", "ebmd"],
    "circulatory": ["sbp"],
}

# Fixed sort order of organ labels (see module docstring).
ORGAN_ORDER = ("blood", "glucose", "immune", "circulatory", "liver", "lipids", "lung", "muscle", "nervous", "kidney", "skeletal")


def organ_sort_key(organ):
    return ORGAN_ORDER.index(organ)


def sort_organs(organs):
    """Sort organ labels in the fixed order ORGAN_ORDER."""
    return sorted(organs, key=organ_sort_key)


def organ_column_key(col):
    """``key`` argument for DataFrame.sort_values: organ columns in ORGAN_ORDER, all other columns unchanged."""
    return col.map(organ_sort_key) if col.name == "organ" else col


# The recorded prediction was written on 2026-10-20 and is kept byte-identical (SHA-256 checked below), with its
# original column names and organ labels. They are translated here when the file is read.
_RECORDED_COLUMNS = {"merkmal": "trait", "richtung_erwartet": "expected_direction", "spez_tertil": "specificity_tertile",
                   "effekt_erwartet_sd": "expected_effect_sd", "traeger_noetig": "carriers_needed",
                   "kohorte_noetig": "cohort_size_needed"}
_FROZEN_ORGANS = {"Blut": "blood", "Immun": "immune", "Niere": "kidney", "Leber": "liver", "Lipide": "lipids",
                  "Glukose": "glucose", "Lunge": "lung", "Muskel": "muscle", "Nerven": "nervous", "Skelett": "skeletal",
                  "Kreislauf": "circulatory"}


def load_recorded_prediction():
    """Read the prediction recorded on October 20, 2026 and print its SHA-256 prefix."""
    sha = hashlib.sha256(config.RECORDED_PREDICTION.read_bytes()).hexdigest()[:16]
    print(f"  SHA-256 of the prediction: {sha} (recorded: {config.RECORDED_PREDICTION_SHA256_PREFIX})")
    v = pd.read_csv(config.RECORDED_PREDICTION, sep="\t").rename(columns=_RECORDED_COLUMNS)
    v["organ"] = v["organ"].map(_FROZEN_ORGANS)
    return v
