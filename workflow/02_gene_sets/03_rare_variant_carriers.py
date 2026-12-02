"""Carrier numbers and homozygote counts from the rare variants that enter the Genebass burden tests.

Added for the AJHG revision (audit A5; reviewer 2, point 17). Genebass gene-QC CAF includes common variants, whereas the
burden tests use only variants with MAF < 1 % (Karczewski et al. 2022). From the per-variant table of `01_download/05_genebass_variant_qc.py` this
script rebuilds, for each gene and burden set, the variants that enter the burden test and counts their carriers.

Burden sets (Genebass definitions): pLoF = LOFTEE high-confidence; missense|LC = missense and in-frame indels plus LOFTEE
low-confidence variants; synonymous = synonymous variants (without LOFTEE class).
Variant filter: allele frequency < 1 %, no Genebass variant filter (filters column empty) and call rate >= 50 % (allele
number >= 0.5 * 2N). Variants with a low call rate (e.g. a repeat deletion in TMPRSS6, called in about 43,000 of 394,841
participants) are not counted in the Genebass gene-QC CAF: for TMPRSS6 the CAF (0.000385) is reproduced only without
them (0.000377), and over all 2,710 genes without common pLoF variants the summed allele counts reproduce the gene-QC CAF
(median ratio 0.99). Their homozygote counts were therefore artefacts of earlier versions of this script. Interval-QC
and capture-region flags are not applied.
Per gene and set:
  n_variants, caf_rare = sum of allele frequencies,
  carriers = expected number of individuals with at least one rare qualifying allele, N * (1 - exp(-m / N)), where
             m = sum over variants of (allele count - homozygote count) and variants are assumed to occur independently
             (for pLoF variants m / N is small and the number equals m; for large missense and synonymous sets the formula
             accounts for people who carry several different rare variants and keeps the number below N),
  homozygotes = sum of homozygote counts (observed individuals homozygous for a rare qualifying variant),
  expected_biallelic_hwe = N * caf_rare^2 (homozygous or compound heterozygous under Hardy-Weinberg),
  n_common_variants = filter-passing variants of the set with allele frequency >= 1 % (not in the burden test),
  carriers_final = carrier number for downstream analyses: the gene-QC number N * (1 - exp(-2 * CAF))
             (`02_gene_sets/02_gene_annotation.py`) if the set has no common variant, otherwise the rare-variant
             reconstruction (carrier_source says which),
and, for comparison, the gene-QC CAF and carrier number used before.
The script then writes carriers_final back into the carrier columns of 02_gene_sets/gene_annotation.tsv.gz (the gene-QC
numbers are kept as carriers_gene_qc_<set>), so that all later scripts use the same carrier numbers. The >= 10 carrier
filter is unaffected: no gene changes sides.

Input: config.DATA_DIR / genebass_variant_qc / <gene_id>.tsv.gz (`01_download/05_genebass_variant_qc.py`), 02_gene_sets/gene_annotation.tsv.gz (`02_gene_sets/02_gene_annotation.py`).
Output: 02_gene_sets/rare_variant_carriers.tsv and the log.
Call: python workflow/02_gene_sets/03_rare_variant_carriers.py
"""
import numpy as np
import pandas as pd

from rcarriers import config

N = 394841
D = config.DATA_DIR / "genebass_variant_qc"
ANNOTATION = config.results("02_gene_sets/gene_annotation.tsv.gz")
A = pd.read_csv(ANNOTATION, sep="\t").set_index("gene_id")
for s in ["plof", "mislc", "syn"]:          # gene-QC numbers (kept when the script runs a second time)
    if f"carriers_gene_qc_{s}" not in A.columns:
        A[f"carriers_gene_qc_{s}"] = A[f"carriers_{s}"]
MIN_CALL_RATE = 0.5
MIS = {"missense_variant", "inframe_insertion", "inframe_deletion"}

rows = []
for f in sorted(D.glob("*.tsv.gz")):
    g = f.name.split(".")[0]
    v = pd.read_csv(f, sep="\t", dtype={"filters": str})
    v = v[v.filters.isna() & (v.allele_number >= MIN_CALL_RATE * 2 * N)]
    common = v[v.allele_frequency >= 0.01]
    v = v[v.allele_frequency < 0.01]
    sets = {"plof": v.lof == "HC",
            "mislc": (v.lof == "LC") | (v.consequence.isin(MIS) & v.lof.isna()),
            "syn": (v.consequence == "synonymous_variant") & v.lof.isna()}
    r = dict(gene_id=g, symbol=A.symbol.get(g))
    common_sets = {"plof": common.lof == "HC",
                   "mislc": (common.lof == "LC") | (common.consequence.isin(MIS) & common.lof.isna()),
                   "syn": (common.consequence == "synonymous_variant") & common.lof.isna()}
    for s, m in sets.items():
        n_common = int(common_sets[s].sum())
        x = v[m]
        caf = x.allele_frequency.sum()
        hom = x.homozygote_count.fillna(0).sum()
        r.update({f"n_variants_{s}": int(len(x)), f"caf_rare_{s}": caf,
                  f"carriers_{s}": int(round(N * -np.expm1(-(x.allele_count - x.homozygote_count.fillna(0)).sum() / N))),
                  f"homozygotes_{s}": int(hom), f"expected_biallelic_hwe_{s}": N * caf ** 2,
                  f"caf_gene_qc_{s}": A[f"caf_{s}"].get(g), f"carriers_gene_qc_{s}": A[f"carriers_gene_qc_{s}"].get(g),
                  f"n_common_variants_{s}": n_common})
        # carriers used downstream: the Genebass gene-QC number when the burden set has no common variant (then the
        # gene-QC CAF describes exactly the variants in the test), else the reconstruction from the rare variants
        qc = A[f"carriers_gene_qc_{s}"].get(g)
        r[f"carriers_final_{s}"] = qc if (n_common == 0 and pd.notna(qc)) else r[f"carriers_{s}"]
        r[f"carrier_source_{s}"] = "gene_qc" if (n_common == 0 and pd.notna(qc)) else "rare_variant_reconstruction"
    rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(config.results("02_gene_sets/rare_variant_carriers.tsv"), sep="\t", index=False, float_format="%.6g")

# carrier numbers of the gene annotation := carriers_final (same numbers in every later script)
for s in ["plof", "mislc", "syn"]:
    old = A[f"carriers_gene_qc_{s}"]
    # only genes with a Genebass burden test in this set (gene-QC number present); others keep NaN
    A[f"carriers_{s}"] = R.set_index("gene_id")[f"carriers_final_{s}"].reindex(A.index).where(old.notna()).fillna(old)
    assert ((old >= 10) == (A[f"carriers_{s}"] >= 10)).all(), f"[{s}] the >= 10 carrier filter would change"
    assert (A[f"carriers_{s}"].dropna() <= N).all(), f"[{s}] carrier number above N"
A.reset_index().to_csv(ANNOTATION, sep="\t", index=False, compression="gzip")
print("gene annotation updated with carriers_final (gene-QC numbers kept as carriers_gene_qc_<set>)")

pd.set_option("display.width", 250)
print(f"Genes: {len(R)}")
for s in ["plof", "mislc", "syn"]:
    print(f"  [{s}] carrier source: {R[f'carrier_source_{s}'].value_counts().to_dict()}")
for s in ["plof", "mislc", "syn"]:
    q = R[R[f"caf_gene_qc_{s}"].notna()]
    ratio = q[f"carriers_{s}"] / q[f"carriers_gene_qc_{s}"]
    print(f"\n[{s}] median carriers rare {q[f'carriers_{s}'].median():.0f} vs gene-QC {q[f'carriers_gene_qc_{s}'].median():.0f}; "
          f"ratio rare/gene-QC median {ratio.median():.3f}; genes with ratio < 0.5: {(ratio < 0.5).sum()}")
    print(f"  observed homozygotes for rare variants: total {q[f'homozygotes_{s}'].sum()}, genes with >= 1: "
          f"{(q[f'homozygotes_{s}'] >= 1).sum()}, max {q[f'homozygotes_{s}'].max()} "
          f"({q.loc[q[f'homozygotes_{s}'].idxmax(), 'symbol']}); share of carriers: median "
          f"{(q[f'homozygotes_{s}'] / q[f'carriers_{s}'].replace(0, np.nan)).median():.5f}, max "
          f"{(q[f'homozygotes_{s}'] / q[f'carriers_{s}'].replace(0, np.nan)).max():.4f}")
    big = q.assign(ratio=ratio).sort_values("ratio").head(12)
    print(big[["symbol", f"caf_gene_qc_{s}", f"caf_rare_{s}", f"carriers_gene_qc_{s}", f"carriers_{s}",
               f"homozygotes_{s}"]].round(5).to_string(index=False))
