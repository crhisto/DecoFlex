"""Accuracy of the estimated proportions."""

from __future__ import annotations

import numpy as np
import pandas as pd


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


def _pearson(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        a, b = a - a.mean(), b - b.mean()
        return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
