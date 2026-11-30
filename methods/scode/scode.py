"""
Orientation: A[i, j] is the effect of TF j on d(x_i)/dt
"""

import numpy as np
import pandas as pd

B_MIN, B_MAX = -10.0, 2.0


def sample_Z(b, t, rng=None, jitter=1e-3):
    """Z[i, c] = exp(b_i * t_c) (+ small uniform jitter, as in the reference code)."""
    Z = np.exp(np.outer(b, t))
    if rng is not None and jitter > 0:
        Z = Z + rng.uniform(-jitter, jitter, size=Z.shape)
    return Z


def fit_W(X, Z):
    """Least-squares W for X ~ W Z, solved for all G genes at once. Returns (W, RSS)."""
    Wt, *_ = np.linalg.lstsq(Z.T, X.T, rcond=None)
    W = Wt.T
    rss = float(np.sum((X - W @ Z) ** 2))
    return W, rss


def scode(X, t, D=4, n_iter=100, b_min=B_MIN, b_max=B_MAX, rng=None):
    """
    One SCODE run (Algorithm 1).

    X : (G, C) expression matrix (log-scale), t : (C,) pseudo-time in [0, 1].
    Returns dict with A (G x G), W (G x D), b (D,), rss (training RSS).
    """
    rng = np.random.default_rng(rng)
    b_best = rng.uniform(b_min, b_max, size=D)
    b_new = b_best.copy()
    W_best, rss_best = None, np.inf

    for _ in range(n_iter):
        # Propose: re-sample one diagonal entry of the current best B.
        b_new[rng.integers(D)] = rng.uniform(b_min, b_max)
        W, r = fit_W(X, sample_Z(b_new, t, rng))
        if r < rss_best:
            rss_best, W_best, b_best = r, W, b_new.copy()
        else:
            b_new = b_best.copy()

    A = W_best @ np.diag(b_best) @ np.linalg.pinv(W_best)
    return {"A": A, "W": W_best, "b": b_best, "rss": rss_best}


def run_replicates(X, t, D, n_runs=100, n_iter=100, seed=0):
    """Run SCODE `n_runs` times independently on all cells."""
    rng = np.random.default_rng(seed)
    runs = []
    for i in range(n_runs):
        runs.append(scode(X, t, D=D, n_iter=n_iter, rng=rng))
        print(f"Completed run {i}")
    return runs


def mean_A(runs):
    """Final estimate: mean A over all runs (averageA.R in the reference repo)."""
    return np.mean([r["A"] for r in runs], axis=0)


def select_variable_tfs(expr, groups, tfs, n_tfs=100, min_frac_cells=0.01):
    """
    Pick the TFs whose group-averaged expression varies most (Section 2.3).

    The paper averages each TF per time point and ranks TFs by the variance of those
    averages. These datasets have no time points, so cell clusters stand in for them.

    expr : cells x genes DataFrame (log-scale); groups : per-cell labels; tfs : candidate TF names.
    """
    tfs = [g for g in expr.columns if g in set(tfs)]
    sub = expr[tfs]
    sub = sub.loc[:, (sub > 0).mean(axis=0) >= min_frac_cells]
    var = sub.groupby(np.asarray(groups)).mean().var(axis=0)
    return var.sort_values(ascending=False).index[:n_tfs].tolist()


def to_regulator_by_target(A, genes):
    """A (targets x regulators) -> DataFrame with rows = regulators, columns = targets,
    the same orientation as CellOracle's coef_matrix."""
    return pd.DataFrame(np.asarray(A).T, index=genes, columns=genes)
