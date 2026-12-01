"""Traits in which recessive diseases point in opposite directions: per-trait means with confidence intervals and a test of
the contrast between genes expected to increase and genes expected to decrease the trait (Figure 2B/C).

Added for the AJHG revision (reviewer 2, point 23: Figure 2B reported means only, without interval or test). Post hoc.
Input: 04_direction_test/direction_gene_values.tsv (`04_direction_test/03_direction_by_gene.py`; centred signed burden z per gene x trait with an expected direction).
For each of the 11 bidirectional traits and each variant class:
  mean centred z of the genes expected to increase (s = +1) and to decrease (s = -1) the trait, with 95% bootstrap
  confidence intervals (genes resampled within the group, 10,000 resamples, percentile intervals);
  contrast = mean(s = +1) - mean(s = -1); one-sided permutation P (expected directions exchanged between the genes of the
  trait, 10,000 permutations), i.e. the same null as the within-trait permutation of `04_direction_test/04_direction_models.py`.
Output: 04_direction_test/traits_with_both_directions.tsv and the log.
Call: python workflow/04_direction_test/05_traits_with_both_directions.py
"""
import numpy as np
import pandas as pd

from rcarriers import config

B = 10000
V = pd.read_csv(config.results("04_direction_test/direction_gene_values.tsv"), sep="\t")
V = V[V.bidirectional_trait]
rows = []
for k, (mask, label) in enumerate([("plof", "pLoF"), ("missense", "missense"), ("synonymous", "synonymous")]):
    col = f"z_centred_{mask}"
    for j, (t, x) in enumerate(V.dropna(subset=[col]).groupby("trait")):
        rng = np.random.default_rng(5400 + 100 * k + j)
        up, dn = x[x.expected_direction == 1][col].values, x[x.expected_direction == -1][col].values
        if len(up) == 0 or len(dn) == 0:
            continue
        boot = {s: np.array([rng.choice(v, len(v)).mean() for _ in range(B)]) for s, v in (("up", up), ("down", dn))}
        obs = up.mean() - dn.mean()
        allv, n_up = np.concatenate([up, dn]), len(up)
        perm = np.empty(B)
        for i in range(B):
            p = rng.permutation(allv)
            perm[i] = p[:n_up].mean() - p[n_up:].mean()
        rows.append(dict(variant_class=label, trait=t, n_increase=len(up), mean_increase=up.mean(),
                         ci_increase_low=np.percentile(boot["up"], 2.5), ci_increase_high=np.percentile(boot["up"], 97.5),
                         n_decrease=len(dn), mean_decrease=dn.mean(), ci_decrease_low=np.percentile(boot["down"], 2.5),
                         ci_decrease_high=np.percentile(boot["down"], 97.5), contrast=obs,
                         p_one_sided=(1 + (perm >= obs).sum()) / (B + 1)))
R = pd.DataFrame(rows)
R.to_csv(config.results("04_direction_test/traits_with_both_directions.tsv"), sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
for label, x in R.groupby("variant_class", sort=False):
    print(f"\n[{label}]")
    print(x.drop(columns="variant_class").round(3).to_string(index=False))
    print(f"  contrasts > 0: {(x.contrast > 0).sum()} of {len(x)}; nominal P < 0.05: {(x.p_one_sided < 0.05).sum()}")
