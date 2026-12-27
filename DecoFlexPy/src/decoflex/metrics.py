"""Accuracy of the estimated proportions."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


def evaluate(truth, estimated):
    """Compare two data frames with cell types in rows and samples in columns.

    Returns the root mean square error (rmsd), the mean absolute error (mad), the
    Pearson correlation and the residual sum of squares (rss), and the first three
    also for each cell type and for each sample.
    """
    truth = truth.loc[estimated.index, estimated.columns].astype(float)
    error = truth - estimated
    result = {
        "rmsd": float(np.sqrt(np.nanmean(error**2))),
        "mad": float(np.nanmean(error.abs())),
        "pearson": _pearson(truth.to_numpy().ravel(), estimated.to_numpy().ravel()),
        "rss": float((error**2).to_numpy().sum()),
    }
    for name, t, e in (("cell_types", truth, estimated),
                       ("samples", truth.T, estimated.T)):
        difference = t - e
        result[name] = pd.DataFrame({
            "rmsd": np.sqrt((difference**2).mean(axis=1)),
            "mad": difference.abs().mean(axis=1),
            "pearson": [_pearson(t.loc[i].to_numpy(), e.loc[i].to_numpy())
                        for i in t.index],
        })
    return result


def compare_conditions(proportions, first, second):
    """Welch's t-test of each cell type between two lists of samples, to find the
    types that change between two conditions."""
    one, two = proportions[list(first)], proportions[list(second)]
    p_values = ttest_ind(one, two, axis=1, equal_var=False).pvalue
    return pd.DataFrame({"mean_1": one.mean(axis=1), "mean_2": two.mean(axis=1),
                         "p_val": p_values}, index=proportions.index)


def grid_search_table(results):
    """One row for each result of the grid search of NMMFlex, with its weights and
    its divergence. The table can be drawn with plots.plot_grid_search()."""
    return pd.DataFrame([{"alpha": r.alpha, "beta": r.beta,
                          "divergence": r.divergence_value,
                          "delta": r.delta_divergence_value} for r in models(results)])


def models(results):
    """The models of a grid search. NMMFlex returns them inside the AsyncResult of
    multiprocessing."""
    return [r.get() if hasattr(r, "get") else r for r in results]


def _pearson(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        a, b = a - a.mean(), b - b.mean()
        return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
