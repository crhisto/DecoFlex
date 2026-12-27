"""Internal view of the single-cell data, and sums over groups of cells."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import sparse


@dataclass
class Cells:
    x: sparse.csr_matrix  # cells x genes
    genes: pd.Index
    types: np.ndarray
    samples: np.ndarray

    @classmethod
    def from_anndata(cls, adata, cell_type, sample=None):
        x = sparse.csr_matrix(adata.X, dtype=float)
        x.eliminate_zeros()
        types = labels(adata, cell_type)
        samples = np.full(len(types), "all", object) if sample is None else labels(
            adata, sample
        )
        return cls(x, pd.Index(adata.var_names), types, samples)

    def keep(self, cells=None, genes=None):
        x, names, types, samples = self.x, self.genes, self.types, self.samples
        if cells is not None:
            x, types, samples = x[cells], types[cells], samples[cells]
        if genes is not None:
            x, names = x[:, names.get_indexer(genes)], pd.Index(genes)
        return Cells(x, names, types, samples)


def labels(adata, column):
    """The column as an array of text, with None in the missing values."""
    values = adata.obs[column]
    return np.where(values.isna(), None, values.astype(str)).astype(object)


def appearance(values):
    """The distinct values, in the order in which they appear."""
    return [v for v in pd.unique(pd.Series(values, dtype=object)) if v is not None]


def codes_of(values, groups):
    """The position in groups of each value, or -1."""
    return pd.Index(groups, dtype=object).get_indexer(values)


def sums_by(x, codes, n_groups):
    """Sum of the rows of x with each code. The rows with code -1 are left out."""
    used = np.flatnonzero(codes >= 0)
    member = sparse.csr_matrix(
        (np.ones(len(used)), (codes[used], used)), shape=(n_groups, x.shape[0])
    )
    return np.asarray((member @ x).todense())
