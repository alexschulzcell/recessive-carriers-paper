"""Direction x organ specificity in UK Biobank (post hoc; added for the AJHG revision, audit A2, F4).

The manuscript reported that, among carrier atlas pairs with |z| > 2, the fraction pointing in the expected disease direction
rises with organ specificity of expression (tertile 3 vs tertile 1, P = 0.0002). That P value was computed interactively
and was not produced by any pipeline script. This script computes it with the same test that was pre-specified for the
Genes & Health replication (`08_cell_type_specificity/05_specificity_and_direction_genes_and_health.py`): statistic = fraction in disease direction in tertile 3 minus tertile 1; null =
permutation of the tertile labels within organs (B = 5000), one-sided p. Cells excluded for clonal haematopoiesis (TET2)
are left out, as in `08_cell_type_specificity/05_specificity_and_direction_genes_and_health.py`.

Carrier z per cell = z_best of the atlas (pLoF or missense z, whichever is larger in absolute value; `07_effect_size/05_carrier_atlas_and_power.py`), as in
the calibration printed by `07_effect_size/05_carrier_atlas_and_power.py`. Also reported: |z| > 3, pLoF only, missense only, synonymous (negative control),
and the version including the TET2 cells (the calibration printed by `07_effect_size/05_carrier_atlas_and_power.py` includes them).

Input: 07_effect_size/carrier_atlas.tsv. Outputs: 08_cell_type_specificity/specificity_and_direction.tsv and the log.
Call: python workflow/08_cell_type_specificity/04_specificity_and_direction.py
"""
import numpy as np
import pandas as pd

from rcarriers import definitions
from rcarriers import config

B = 5000
X = pd.read_csv(config.results("07_effect_size/carrier_atlas.tsv"), sep="\t")
X = X[X.specificity_tertile.notna()].copy()
# z_best exactly as in `07_effect_size/05_carrier_atlas_and_power.py` (not stored in the atlas table)
X["z_best"] = np.where(np.abs(np.nan_to_num(X.z_plof)) >= np.abs(np.nan_to_num(X.z_missense)), X.z_plof, X.z_missense)


def run(df, zcol, thr, label, seed):
    rng = np.random.default_rng(seed)
    k = df[np.isfinite(df[zcol]) & (np.abs(df[zcol]) > thr)]
    ok = ((k.expected_direction * k[zcol]) > 0).values
    t = k.specificity_tertile.values
    o = k.organ.values
    frac = {x: ok[t == x].mean() for x in (1, 2, 3)}
    n = {x: int((t == x).sum()) for x in (1, 2, 3)}
    obs = frac[3] - frac[1]
    idx = [np.where(o == g)[0] for g in definitions.sort_organs(np.unique(o))]
    dd = np.empty(B)
    for i in range(B):
        tp = t.copy()
        for ix in idx:
            tp[ix] = rng.permutation(tp[ix])
        dd[i] = ok[tp == 3].mean() - ok[tp == 1].mean()
    p = (1 + (dd >= obs).sum()) / (B + 1)
    print(f"{label:40s} n {len(k):4d}: T1 {frac[1]:.3f}/{n[1]} T2 {frac[2]:.3f}/{n[2]} T3 {frac[3]:.3f}/{n[3]} | "
          f"T3-T1 {obs:+.3f} (perm {dd.mean():+.3f} +- {dd.std():.3f}), one-sided p {p:.4f}", flush=True)
    return dict(analysis=label, z=zcol, threshold=thr, n=len(k), frac_t1=frac[1], frac_t2=frac[2], frac_t3=frac[3],
                n_t1=n[1], n_t2=n[2], n_t3=n[3], diff_t3_t1=obs, perm_mean=dd.mean(), perm_sd=dd.std(), p_one_sided=p, B=B)


main = X[X.status != "excluded_clonal_haematopoiesis"]
rows = [
    run(main, "z_best", 2, "main: z_best |z|>2, without TET2", 361),
    run(main, "z_best", 3, "z_best |z|>3, without TET2", 362),
    run(main, "z_plof", 2, "pLoF only |z|>2, without TET2", 363),
    run(main, "z_missense", 2, "missense only |z|>2, without TET2", 364),
    run(main, "z_synonymous", 2, "synonymous (control) |z|>2, without TET2", 365),
    run(X, "z_best", 2, "z_best |z|>2, including TET2 (as `07_effect_size/05_carrier_atlas_and_power.py`)", 366),
]
pd.DataFrame(rows).to_csv(config.results("08_cell_type_specificity/specificity_and_direction.tsv"), sep="\t", index=False, float_format="%.4f")
