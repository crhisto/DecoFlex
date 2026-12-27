"""Reference profiles of the cell types, and pseudo bulk samples."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ._cells import Cells, appearance, codes_of, sums_by


def build_reference(
    adata, cell_type, sample=None, cell_types=None, reference_type="basis.mvw",
    cell_sizes=None,
):
    """Mean expression profile of each cell type, as in SCDC.

    adata holds the counts, with cells in rows. cell_type and sample are the names
    of columns of adata.obs. 'basis.mvw' divides each gene by its maximal variance
    between cell types before building the profiles, and 'basis' does not. The sum
    of each profile is the mean number of counts of its cells, or the one in
    cell_sizes, a dictionary with all the cell types. Returns a data frame with genes
    in rows and cell types in columns.
    """
    cells = Cells.from_anndata(adata, cell_type, sample)
    groups = appearance(cells.types) if cell_types is None else list(cell_types)
    if cell_sizes is not None:
        missing = [name for name in groups if name not in cell_sizes]
        if missing:
            raise ValueError(f"These cell types are not in cell_sizes: {missing}")
        cell_sizes = np.array([cell_sizes[name] for name in groups], float)
    return reference_of(cells, cells.types, groups, reference_type, cell_sizes)


def reference_of(cells, groups_of_cells, groups, reference_type, cell_sizes=None):
    if reference_type not in ("basis", "basis.mvw"):
        raise ValueError(f"reference_type must be 'basis' or 'basis.mvw', not "
                         f"{reference_type!r}")
    group = codes_of(groups_of_cells, groups)
    used = group >= 0
    samples = appearance(cells.samples[used])
    sample = codes_of(cells.samples, samples)
    n_groups, n_samples = len(groups), len(samples)
    missing = np.setdiff1d(np.arange(n_groups), group)
    if len(missing):
        raise ValueError(f"There are no cells of: {[groups[i] for i in missing]}")

    # One row for each group and sample: number of cells, sums and variances.
    pair = np.where(used, group * n_samples + sample, -1)
    n_cells = np.bincount(pair[used], minlength=n_groups * n_samples)
    sums = sums_by(cells.x, pair, n_groups * n_samples)
    expressed = sums.sum(axis=0) > 0
    sums = sums[:, expressed]

    with np.errstate(divide="ignore", invalid="ignore"):
        # A group that is not in a sample is left out of its means (NaN).
        size = (sums.sum(axis=1) / n_cells).reshape(n_groups, n_samples)
        size = np.nanmean(size, axis=1) if cell_sizes is None else cell_sizes
        if reference_type == "basis.mvw":
            weight = np.sqrt(_variance_weights(cells.x, pair, n_cells, sums,
                                               expressed, n_groups, n_samples))
            sums = sums / np.tile(weight, (n_groups, 1))
        profiles = sums / sums.sum(axis=1, keepdims=True)
        profiles = profiles.reshape(n_groups, n_samples, -1) * size[:, None, None]
    usable = ~np.isnan(profiles)
    n_usable = usable.sum(axis=1)
    if (n_usable == 0).any():
        bad = [groups[i] for i in np.flatnonzero((n_usable == 0).any(axis=1))]
        raise ValueError(f"The cells of {bad} do not have enough expression to "
                         f"build a '{reference_type}' reference")
    basis = np.where(usable, profiles, 0).sum(axis=1) / n_usable
    return pd.DataFrame(basis.T, index=cells.genes[expressed], columns=groups)


def _variance_weights(x, pair, n_cells, sums, expressed, n_groups, n_samples):
    """Maximal variance of each gene between groups, for each sample (rows). It is
    relative to the median gene and limited to the quantiles 0.15 and 0.85."""
    squares = sums_by(x.multiply(x).tocsr(), pair, len(n_cells))[:, expressed]
    n = n_cells[:, None]
    variance = (squares - sums**2 / n) / (n - 1)
    # Constant genes can leave a rounding error instead of zero. A single cell
    # does not have variance.
    variance = np.where((n > 1) & (variance > 1e-12 * squares), variance, 0)
    largest = variance.reshape(n_groups, n_samples, -1).max(axis=0)
    median = np.median(largest, axis=1, keepdims=True)
    largest = largest / np.where(median == 0, 1, median)
    smallest = np.where(largest > 0, largest, np.inf).min(axis=1, keepdims=True)
    low, high = np.quantile(largest, [0.15, 0.85], axis=1, keepdims=True)
    return np.minimum(np.maximum(largest, np.maximum(low, smallest)), high)


def pseudo_bulk(adata, cell_type, sample):
    """Add up the cells of each sample. Returns the bulk data (genes x samples) and
    the true proportions (cell types x samples)."""
    cells = Cells.from_anndata(adata, cell_type, sample)
    known = np.array([t is not None for t in cells.types])
    cells = cells.keep(cells=known)
    samples = appearance(cells.samples)
    types = appearance(cells.types)
    sample_code = codes_of(cells.samples, samples)
    bulk = pd.DataFrame(sums_by(cells.x, sample_code, len(samples)).T,
                        index=cells.genes, columns=samples)
    number = np.zeros((len(types), len(samples)))
    np.add.at(number, (codes_of(cells.types, types), sample_code), 1)
    return bulk, pd.DataFrame(number / number.sum(axis=0), index=types,
                              columns=samples)
