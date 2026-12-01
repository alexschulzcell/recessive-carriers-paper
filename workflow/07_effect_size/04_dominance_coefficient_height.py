"""Dominance coefficient h: main test on height, sensitivity analyses, literature heterozygotes.

Extends `07_effect_size/03_dominance_coefficient.py` in three ways:
1. Main test restricted to height (reason given in `07_effect_size/02_patient_values_scale.py`: only there are the patient values clinical SDS on percentile
   charts and thus in the same units as beta_het). This is a deviation from PRAEREG_stufe9.md part C and is reported
   as such.
2. Sensitivity analysis without clipped rows (|SDS| = 8): for patients beyond the scale the denominator of h is not
   reliable.
3. Literature h computed correctly: `07_effect_size/03_dominance_coefficient.py` computes h_lit = (het mean - reference mean) / reference SD, which fails
   when the heterozygote value was already extracted in SDS units (marked in the note column, see HET_SDS_MARKER).
   Those rows are used directly here.
Also translates h for height into centimetres.

Inputs: 07_effect_size/dominance_coefficient.tsv, 07_effect_size/patient_values.tsv.
Outputs: 07_effect_size/dominance_coefficient_height.tsv; dominance_coefficient_height_tests.tsv (main test, sensitivity
         analyses, H2, H3); dominance_coefficient_literature_heterozygotes.tsv.
Call: python workflow/07_effect_size/04_dominance_coefficient_height.py
"""
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, mannwhitneyu, spearmanr

from rcarriers import config

# Marker written by the literature extraction into the note column when the heterozygote value is already an SDS
# (raw data; the marker text is kept as extracted).
HET_SDS_MARKER = "HET_EINHEIT=SDS"

X = pd.read_csv(config.results("07_effect_size/dominance_coefficient.tsv"), sep="\t")
L = pd.read_csv(config.results("07_effect_size/patient_values.tsv"), sep="\t")
print(f"Pairs with h: {len(X)}; genes: {X.symbol.nunique()}")


TESTS = []   # H1 main test and sensitivity analyses, H2, H3: written to dominance_coefficient_height_tests.tsv


def h1(d, name):
    if len(d) < 3:
        print(f"  {name:38s} n {len(d)} -- too few")
        return
    w5 = wilcoxon(d.h - 0.5, alternative="less").pvalue
    w0 = wilcoxon(d.h, alternative="greater").pvalue
    print(f"  {name:38s} n {len(d):3d}  median h {d.h.median():+.4f}  IQR {d.h.quantile(.25):+.4f}..{d.h.quantile(.75):+.4f}"
          f"  fraction>0 {(d.h > 0).mean():.2f}  p(h<0.5) {w5:.1e}  p(h>0) {w0:.4f}")
    TESTS.append(dict(test="H1", analysis=name, n=len(d), median_h=d.h.median(), q1=d.h.quantile(.25), q3=d.h.quantile(.75),
                      fraction_positive=(d.h > 0).mean(), p_h_below_half=w5, p_h_above_zero=w0))


print("\n=== H1: median h ===")
h1(X, "all traits (as `07_effect_size/03_dominance_coefficient.py`)")
h1(X[X.trait == "height"], "MAIN TEST: height only")
h1(X[X.trait != "height"], "all except height")
print("\n  Sensitivity analyses:")
clipped = X.sds_patients.abs() >= 7.999
h1(X[~clipped], "without clipped rows (|SDS| = 8)")
h1(X[(X.trait == "height") & ~clipped], "height, without clipped rows")
h1(X[X.het_source == "AZ"], "AZ carrier effects only (not calibrated)")
h1(X[X.patients_n >= 8], "studies with n >= 8 patients only")
h1(X[(X.trait == "height") & (X.patients_n >= 8)], "height, n >= 8 patients")

print("\n=== H2: main product genes (W1 or W2b) ===")
for sub, label in [(X, "all"), (X[X.trait == "height"], "height only")]:
    a, b = sub[sub.main == True].h, sub[sub.main != True].h  # noqa: E712
    if len(a) >= 3 and len(b) >= 3:
        p_mw = mannwhitneyu(a, b, alternative='greater').pvalue
        print(f"  {label:14s} main product {a.median():+.4f} (n {len(a)}) vs other {b.median():+.4f} (n {len(b)}); "
              f"one-sided MW p {p_mw:.3f}")
        TESTS.append(dict(test="H2", analysis=f"main-product genes vs others, {label}", n=len(a) + len(b), median_h=a.median(),
                          median_h_other=b.median(), n_main=len(a), n_other=len(b), p=p_mw))

print("\n=== H3: h ~ s_het ===")
for sub, label in [(X, "all"), (X[X.trait == "height"], "height only")]:
    y = sub.dropna(subset=["post_mean"])
    if len(y) >= 5:
        r, p = spearmanr(y.h, y.post_mean)
        print(f"  {label:14s} rho {r:+.3f}, one-sided p {p / 2 if r > 0 else 1 - p / 2:.3f} (n {len(y)})")
        TESTS.append(dict(test="H3", analysis=f"h against s_het, {label}", n=len(y), rho=r, p=p / 2 if r > 0 else 1 - p / 2))

print("\n=== Validation with heterozygotes from the literature ===")
M = L[L.het_literature_mean.notna()].copy()
M["sds_unit"] = M.note.astype(str).str.contains(HET_SDS_MARKER, case=False)
rows = []
for _, r in M.iterrows():
    if r.sds_unit:
        sds_het = r.het_literature_mean                      # already in SDS
        kind = "literature SDS"
    elif pd.notna(r.control_or_reference_mean) and r.reference_sd and r.reference_sd > 0:
        sds_het = (r.het_literature_mean - r.control_or_reference_mean) / r.reference_sd
        kind = "from raw value"
    else:
        continue
    hh = X[(X.symbol == r.symbol) & (X.trait == r.trait)].h
    rows.append(dict(symbol=r.symbol, trait=r.trait, het_n=r.het_n, sds_het=sds_het,
                     sds_patients=r.sds_patients, h_lit=sds_het / r.sds_patients,
                     h_ours=hh.iloc[0] if len(hh) else np.nan, kind=kind))
V = pd.DataFrame(rows)
print(V.round(3).to_string(index=False) if len(V) else "  none")
if len(V):
    print(f"\n  median h_lit {V.h_lit.median():+.3f} (n {len(V)}); median of our h for the same pairs "
          f"{V.h_ours.median():+.3f}")

print("\n=== What h means in numbers (height) ===")
Hh = X[(X.trait == "height") & X.b_het.notna()].copy()
Hh["cm_carrier"] = Hh.b_het * 9.3            # UK Biobank SD of height ~9.3 cm
Hh["cm_patient"] = Hh.sds_patients * 9.3
print(f"  median carrier effect {Hh.cm_carrier.median():+.2f} cm  versus  median patient {Hh.cm_patient.median():+.1f} cm")
print(f"  range carriers: {Hh.cm_carrier.min():+.2f} to {Hh.cm_carrier.max():+.2f} cm")
print(Hh.sort_values("h", ascending=False)[["symbol", "patients_n", "sds_patients", "b_het", "cm_carrier", "h"]]
      .head(8).round(3).to_string(index=False))
X.to_csv(config.results("07_effect_size/dominance_coefficient_height.tsv"), sep="\t", index=False, float_format="%.4f")
pd.DataFrame(TESTS).to_csv(config.results("07_effect_size/dominance_coefficient_height_tests.tsv"), sep="\t", index=False,
                         float_format="%.5g")
V.to_csv(config.results("07_effect_size/dominance_coefficient_literature_heterozygotes.tsv"), sep="\t", index=False,
         float_format="%.5g")
