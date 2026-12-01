"""Tables of the a priori definitions (Table S10 of the paper), written directly from the definitions in the analysis scripts.

11_supplemental_tables/definitions_gene_classes.tsv         gene classes MATRIX/LYSOSOME/CILIUM (`10_skeletal_example/06_matrix_genes.py`), SECRETED/CATABOLIC/CILIUM_ORGANS
                                 (`08_cell_type_specificity/06_mechanism_classes.py`), W1 GO terms and W2 tissues per organ (`08_cell_type_specificity/01_main_product_genes.py`), W4 cell type of the main product
                                 per organ (`08_cell_type_specificity/03_main_product_cell_type.py`); GO names from go-basic.obo, gene counts (`10_skeletal_example/06_matrix_genes.py`) from 10_skeletal_example/go_classes.tsv;
                                 the column 'obsolete' marks terms that are obsolete in the GO release used (then without
                                 descendants or annotations).
11_supplemental_tables/definitions_organ_to_mp_terms.tsv    organ -> MP top-level terms (ORGAN_TO_MP of `07_effect_size/07_mouse_knockouts.py`).
11_supplemental_tables/definitions_organ_to_icd10_blocks.tsv  organ block -> the 122 pre-selected ICD-10 codes (config.ICD10_SELECTION) with the
                                 pre-specified chapter ranges (PRAEREG_diagnosen.md); checks that every code lies within the
                                 range of its organ.
The definitions are read from the scripts with ast (no transcription, nothing is executed).
`11_supplemental_tables/02_tables_of_first_submission.py` copies these tables into the supplemental table folder.
Call: python workflow/11_supplemental_tables/01_definition_tables.py
"""
import ast
import re
from pathlib import Path

import pandas as pd

from rcarriers import definitions
from rcarriers import config

WORKFLOW = Path(__file__).resolve().parents[1]   # definitions are read from the scripts that use them


def literal(script, name):
    """Literal assignment `name = ...` from a script (ast, without executing it)."""
    for n in ast.parse((WORKFLOW / script).read_text(encoding="utf-8")).body:
        if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == name for t in n.targets):
            return ast.literal_eval(n.value)
    raise KeyError(f"{name} not in {script}")


def go_lists(script, name):
    """GO roots per class of a class assignment such as GO_CLASSES / MECHANISM_CLASSES in `10_skeletal_example/06_matrix_genes.py`/`08_cell_type_specificity/06_mechanism_classes.py`."""
    source = (WORKFLOW / script).read_text(encoding="utf-8")
    for n in ast.parse(source).body:
        if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == name for t in n.targets):
            return {ast.literal_eval(k): re.findall(r"GO:\d{7}", ast.get_source_segment(source, v))
                    for k, v in zip(n.value.keys, n.value.values)}
    raise KeyError(f"{name} not in {script}")


def write(df, name):
    df.to_csv(config.results(name), sep="\t", index=False, lineterminator="\n")


go_names, cur = {}, None
for line in open(config.REF_DIR / "go-basic.obo", encoding="utf-8"):
    if line.startswith("["):
        cur = None
    elif line.startswith("id: GO:"):
        cur = line.split()[1]
    elif line.startswith("name: ") and cur and cur not in go_names:
        go_names[cur] = line[6:].strip()
    elif line.startswith("namespace: ") and cur:
        go_names[cur + "_ns"] = line.split()[1]

# --- ST7a
GROUP_LABEL = {"LYSO": "LYSOSOME"}   # class label of `10_skeletal_example/06_matrix_genes.py` as shown in the table
rows = []
n_class = pd.read_csv(config.results("10_skeletal_example/go_classes.tsv"), sep="\t").category.value_counts()
for k, terms in go_lists("10_skeletal_example/06_matrix_genes.py", "GO_CLASSES").items():
    for t in terms:
        rows.append(dict(part="skeletal mechanism (10_skeletal_example/06_matrix_genes.py)", group=GROUP_LABEL.get(k, k), identifier=t,
                         name=go_names.get(t), ontology=go_names.get(t + "_ns"),
                         rule="GO term including descendants (is_a, part_of); precedence MATRIX > LYSOSOME > CILIUM",
                         n_genes_annotated=int(n_class.get(k, 0))))
for k, terms in go_lists("08_cell_type_specificity/06_mechanism_classes.py", "MECHANISM_CLASSES").items():
    for t in terms:
        rows.append(dict(part="mechanism across organs (08_cell_type_specificity/06_mechanism_classes.py, pre-specified)", group=k, identifier=t,
                         name=go_names.get(t), ontology=go_names.get(t + "_ns"),
                         rule="GO term including descendants; precedence SECRETED > CATABOLIC > CILIUM"))
for o, terms in literal("08_cell_type_specificity/01_main_product_genes.py", "MAIN_PRODUCT_GO").items():
    for t in terms:
        rows.append(dict(part="W1 Gene Ontology main product (08_cell_type_specificity/01_main_product_genes.py, pre-specified)", group=o, identifier=t,
                         name=go_names.get(t), ontology=go_names.get(t + "_ns"),
                         rule="GO term including descendants"
                              + ("; skeleton = reference (MATRIX from 10_skeletal_example/06_matrix_genes.py), not part of the test"
                                 if o == "skeletal" else "")))
for o, terms in literal("08_cell_type_specificity/01_main_product_genes.py", "MAIN_PRODUCT_TISSUES").items():
    for t in terms:
        rows.append(dict(part="W2a/W2b tissue (08_cell_type_specificity/01_main_product_genes.py, pre-specified)", group=o, identifier=t, name=t,
                         ontology="HPA rna_tissue_consensus",
                         rule="maximum nTPM over the organ's tissues; specificity log2((nTPM+1)/(median over tissues+1)); "
                              "top tertile within organ"))
for o, terms in literal("08_cell_type_specificity/03_main_product_cell_type.py", "PRODUCER_CELLS").items():
    for t in terms:
        rows.append(dict(part="W4 cell type of the main product (08_cell_type_specificity/03_main_product_cell_type.py, pre-specified)", group=o, identifier=t, name=t,
                         ontology="HPA rna_single_cell_type",
                         rule="maximum nCPM over the organ's cell types; specificity log2((nCPM+1)/(median over cell types+1)); "
                              "top tertile within organ"))
T = pd.DataFrame(rows).astype({"n_genes_annotated": "Int64"})
T["obsolete"] = T.name.fillna("").str.startswith("obsolete ")
write(T, "11_supplemental_tables/definitions_gene_classes.tsv")
print("ST7a:", T.groupby("part", sort=False).size().to_dict(),
      "| GO names missing:", int(T[T.ontology != T.ontology].shape[0]),
      "| obsolete in go-basic.obo:", T[T.obsolete].identifier.tolist())

# --- ST7b
from rcarriers.impc_mouse import ORGAN_TO_MP   # noqa: E402
T = pd.DataFrame([dict(organ=o, mp_top_level_term=m) for o, ms in ORGAN_TO_MP.items() for m in ms])
write(T, "11_supplemental_tables/definitions_organ_to_mp_terms.tsv")
print("ST7b:", len(T), "rows,", T.organ.nunique(), "organs,", T.mp_top_level_term.nunique(), "MP terms")

# --- ST7c
# pre-specified ICD-10 chapter ranges per organ (PRAEREG_diagnosen.md, fixed before loading the data)
BLOCK = {"blood": "D50-D77", "immune": "D80-D89", "kidney": "N00-N29", "liver": "K70-K83", "lipids": "E78",
         "glucose": "E10-E16", "lung": "J40-J99", "muscle": "G70-G73, M60-M63",
         "nervous": "G00-G69, G74-G99, F00-F03, F70-F79", "skeletal": "M15-M19, M40-M43, M80-M94, Q65-Q79",
         "circulatory": "I00-I99"}


def in_block(code, blocks):
    for r in blocks.split(", "):
        a, z = (r.split("-") + [r])[:2]
        if a[0] == code[0] and int(a[1:]) <= int(code[1:3]) <= int(z[1:]):
            return True
    return False


S = pd.read_csv(config.ICD10_SELECTION, sep="\t")
S["pre-specified_blocks"] = S.organ.map(BLOCK)
S["in_block"] = [in_block(c, b) for c, b in zip(S.icd, S["pre-specified_blocks"])]
S["description_short"] = S.description.str.extract(r"\((.*)\)$")[0]
T = (S[["organ", "pre-specified_blocks", "icd", "description_short", "n_cases", "analysis_id", "in_block"]]
     .sort_values(["organ", "icd"], key=definitions.organ_column_key)
     .rename(columns={"icd": "icd10", "description_short": "description"}))
write(T, "11_supplemental_tables/definitions_organ_to_icd10_blocks.tsv")
codes_per_organ = T.groupby("organ").size()
print("ST7c:", len(T), "codes;", codes_per_organ.reindex(definitions.sort_organs(codes_per_organ.index)).to_dict(),
      "| outside the block:", T[~T.in_block].icd10.tolist())
