"""Two-way fixed-effects helpers for gene x trait matrices (used by `03_organ_matched_test/02_enrichment_models.py` and `04_direction_test/04_direction_models.py`).

For a gene x trait matrix Y with valid pairs M, the model y_gt = a_g + b_t + delta * x_gt + e_gt is fitted with the
within estimator: Y and X are demeaned by gene and by trait over the valid pairs (alternating projections, which converge
to the exact two-way within transformation also for unbalanced matrices). Standard errors are cluster-robust with genes as
clusters.
"""
import numpy as np
import pandas as pd


def within(Y, M, iters=500, tol=1e-12):
    """Two-way within transformation of Y over the valid pairs M."""
    Y = np.where(M, Y, 0.0).astype(float)
    nr, nc = M.sum(1), M.sum(0)
    for _ in range(iters):
        r = Y.sum(1) / np.maximum(nr, 1)
        Y = np.where(M, Y - r[:, None], 0.0)
        c = Y.sum(0) / np.maximum(nc, 1)
        Y = np.where(M, Y - c[None, :], 0.0)
        if np.abs(r).max() < tol and np.abs(c).max() < tol:
            break
    return Y


def fit(Y, X, M):
    """delta and its cluster-robust (gene) standard error for y = a_g + b_t + delta * x + e."""
    yt, xt = within(Y, M), within(X, M)
    sxx = (xt ** 2).sum()
    d = (yt * xt).sum() / sxx
    e = np.where(M, yt - d * xt, 0.0)
    G = int((M.sum(1) > 0).sum())
    v = ((xt * e).sum(1) ** 2).sum() / sxx ** 2 * G / (G - 1)
    return d, float(np.sqrt(v))


def delta_given_within_y(Y_t, X, M):
    """delta for a new X when Y is already within-transformed (sum(Y_t * X_t) = sum(Y_t * X))."""
    xt = within(X, M)
    return (Y_t * X).sum() / (xt ** 2).sum()


def strata(annotation, genes, carriers, n_loeuf=10, n_cds=5, n_carriers=5):
    """Index arrays of genes within strata of LOEUF decile x coding-length quintile x carrier-number quintile."""
    a = annotation.reindex(genes)
    lo = pd.qcut(a.oe_lof_upper, n_loeuf, labels=False, duplicates="drop").fillna(-1).values
    cd = pd.qcut(a.cds_length, n_cds, labels=False, duplicates="drop").fillna(-1).values
    ca = pd.qcut(pd.Series(carriers), n_carriers, labels=False, duplicates="drop").fillna(-1).values
    key = lo * 100 + cd * 10 + ca
    return [np.where(key == k)[0] for k in np.unique(key)]


def permute_within(n, groups, rng):
    """Permutation of range(n) that only exchanges indices within each group (indices outside groups stay)."""
    p = np.arange(n)
    for ix in groups:
        p[ix] = ix[rng.permutation(len(ix))]
    return p


def fit_adjusted(Y, X, W, M):
    """gamma and cluster-robust SE for y = a_g + b_t + gamma * x + kappa * w + e (Frisch-Waugh: x and y are residualised on
    the within-transformed covariate w). Returns (gamma, se, wt) with wt the within-transformed covariate for reuse."""
    yt, xt, wt = within(Y, M), within(X, M), within(W, M)
    ww = (wt ** 2).sum()
    yr, xr = yt - wt * (wt * yt).sum() / ww, xt - wt * (wt * xt).sum() / ww
    sxx = (xr ** 2).sum()
    g = (yr * xr).sum() / sxx
    e = np.where(M, yr - g * xr, 0.0)
    G = int((M.sum(1) > 0).sum())
    v = ((xr * e).sum(1) ** 2).sum() / sxx ** 2 * G / (G - 1)
    return g, float(np.sqrt(v)), wt


def gamma_adjusted_given(Y_r, wt, X, M):
    """gamma for a new X when Y is already within-transformed and residualised on wt."""
    xt = within(X, M)
    xr = xt - wt * (wt * xt).sum() / (wt ** 2).sum()
    return (Y_r * xr).sum() / (xr ** 2).sum()
