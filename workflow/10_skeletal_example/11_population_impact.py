"""Population impact of carrier effects (pre-specified, descriptive; PRAEREG_stufe9.md, part B).

Pre-specified descriptive analysis (test register no. 32; deviation: TG, platelets, creatinine and WBC were added and were
not pre-specified). Per trait: recessive genes of the matching organ (height: recessive nosology genes, AR_nos) with a Genebass
pLoF burden FDR < 0.05 within the gene set; effect per carrier from AZ PheWAS (European ancestry, PTV, SD units); carrier
frequency f = carriers / N (Genebass pLoF; since the AJHG revision from the rare variants of the burden test, `02_gene_sets/03_rare_variant_carriers.py`). Summary measures: fraction of people with >= 1 pLoF carrier genotype;
attributable fraction at the tails < -2 SD and > +2 SD; variance explained sum f * beta^2. Conservative version: only genes
with AZ p < 1e-4. In addition the carrier fraction over ALL genes of the set (silent or not).

Inputs: 02_gene_sets/gene_annotation.tsv.gz, 03_organ_matched_test/organ_fractions_recessive.tsv.gz, Genebass and AZ PheWAS files.
Output: 10_skeletal_example/population_impact.tsv
Call: python workflow/10_skeletal_example/11_population_impact.py
"""
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

from rcarriers import config

N = 394841
annotation = pd.read_csv(config.results("02_gene_sets/gene_annotation.tsv.gz"), sep="\t")
# AJHG revision (audit A5, F17): carrier frequencies from the rare variants that enter the burden test (`02_gene_sets/03_rare_variant_carriers.py`). The
# gene-QC count 2 * CAF * N also counts common variants (e.g. FAM20C, CAF 0.26), which inflated the carrier fractions.
rare_file = config.results("02_gene_sets/rare_variant_carriers.tsv")
if rare_file.exists():
    rare = pd.read_csv(rare_file, sep="\t").set_index("gene_id").carriers_final_plof
    annotation["carriers_rare_plof"] = annotation.gene_id.map(rare).fillna(annotation.carriers_plof)
    print("Carrier frequencies from the rare variants of the burden test (`02_gene_sets/03_rare_variant_carriers.py`)")
else:
    annotation["carriers_rare_plof"] = annotation.carriers_plof
    print("Carrier frequencies from the Genebass gene QC (`02_gene_sets/03_rare_variant_carriers.py` not run)")
organ_fractions = pd.read_csv(config.results("03_organ_matched_test/organ_fractions_recessive.tsv.gz"), sep="\t")
members = organ_fractions[organ_fractions.frac >= 0.2]
# trait (AZ code) -> (organ, Genebass trait code)
TRAITS = {"height": ("skeletal", "height"), "hdl": ("lipids", "hdl"), "tg": ("lipids", "tg"), "hb": ("blood", "hb"),
          "mcv": ("blood", "mcv"), "plt": ("blood", "plt"), "urate": ("kidney", "urate"), "creat": ("kidney", "creat"),
          "bili": ("liver", "bili"), "wbc": ("immune", "wbc")}
rows = []
for t, (organ, gb) in TRAITS.items():
    genes = set(annotation[annotation.set == "AR_nos"].gene_id) if t == "height" else set(members[members.organ == organ].gene_id)
    g = pd.read_csv(config.GENEBASS_DIR / f"genebass_{gb}_plof.tsv.gz", sep="\t")[["gene_id", "Pvalue_Burden"]].dropna().merge(
        annotation[["gene_id", "symbol", "keep_plof", "caf_plof", "carriers_plof", "carriers_rare_plof"]], on="gene_id")
    g = g[g.gene_id.isin(genes) & (g.keep_plof == True) & (g.carriers_plof >= 10)].copy()  # noqa: E712
    g["q"] = multipletests(g.Pvalue_Burden, method="fdr_bh")[1]
    az = pd.read_csv(config.AZPHEWAS_DIR / f"az_{t}_ptv.tsv.gz", sep="\t")
    az = az[az.ancestry == "European"][["gene_name", "beta", "pvalue", "yes_qv"]]
    x = g[g.q < 0.05].merge(az, left_on="symbol", right_on="gene_name")
    all_f = (g.carriers_rare_plof / N).clip(upper=0.5)
    fraction_all = 1 - np.prod(1 - all_f)
    fraction_all_gene_qc = 1 - np.prod(1 - (2 * g.caf_plof).clip(upper=0.5))   # as in the first submission (2 x Genebass CAF)
    for analysis, sel in [("FDR<0.05", x.index == x.index), ("conservative AZ p<1e-4", x.pvalue < 1e-4)]:
        y = x[sel]
        f = (y.carriers_rare_plof / N).values
        b = y.beta.values
        carrier_fraction = 1 - np.prod(1 - f)
        lo = (f * (norm.cdf(-2 - b) - norm.cdf(-2)))[b < 0].sum() / norm.cdf(-2)
        hi = (f * (norm.sf(2 - b) - norm.sf(2)))[b > 0].sum() / norm.sf(2)
        rows.append(dict(trait=t, analysis=analysis, n_genes=len(y), carrier_fraction=carrier_fraction,
                         one_in=round(1 / carrier_fraction) if carrier_fraction > 0 else np.nan,
                         AF_lower=lo, AF_upper=hi, variance_explained=(f * b ** 2).sum(), carriers_all_AR_genes=fraction_all,
                         carriers_all_AR_genes_gene_qc=fraction_all_gene_qc,
                         genes=", ".join(y.sort_values("beta").symbol.head(8))))
R = pd.DataFrame(rows)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 80)
print(R.round(4).to_string(index=False))
R.to_csv(config.results("10_skeletal_example/population_impact.tsv"), sep="\t", index=False)
