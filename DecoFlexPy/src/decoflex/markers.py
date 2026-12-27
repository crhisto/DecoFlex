"""Marker genes: tests and minimum correlation strategy."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy.special import ndtr

from ._cells import Cells, appearance, codes_of, sums_by
from ._tests import NOT_TESTED, TESTS

# R returns 0 for the tails of the normal distribution beyond this value, which
# decides the order of the genes with the smallest p-values.
_R_TAIL_LIMIT = 37.5193

# Part of the cells that a group must have to be sampled, and that is left of it.
_BIG_GROUP = 0.7


def find_markers(
    adata, cell_type, cell_types=None, logfc_threshold=2.0, p_val_adj=0.05,
    test="wilcox", marker_strategy=None,
):
    """Genes with a higher expression in each cell type than in the rest.

    The tests are the ones of Seurat, with the same filters: the gene has to be in
    10% of the cells of one of the sides. The values are used as they are, without
    normalization. Returns a data frame for each cell type, ordered by p-value and
    then by fold change.

    test: 'wilcox', 't', 'bimod' (likelihood ratio for values with many zeros),
        'negbinom' and 'poisson' (regressions of the counts) or 'LR' (logistic
        regression of the group).
    marker_strategy: 'threshold_cut' tests a sample of the cells of the groups that
        have 70% of them or more. 'convert_inf_to_zero' takes as zero the p-values
        that can not be calculated, instead of leaving out those genes.
    """
    cells = Cells.from_anndata(adata, cell_type)
    groups = appearance(cells.types) if cell_types is None else list(cell_types)
    return markers_of(cells, cells.types, groups, logfc_threshold, p_val_adj,
                      test=test, marker_strategy=marker_strategy)


def markers_of(cells, groups_of_cells, groups, logfc_threshold, p_val_adj,
               ordering_strategy="pvalue_foldchange", test="wilcox",
               marker_strategy=None):
    if test != "wilcox" and test not in TESTS:
        raise ValueError(f"test must be one of {['wilcox', *TESTS]}, not {test!r}")
    if marker_strategy not in (None, "convert_inf_to_zero", "threshold_cut"):
        raise ValueError("marker_strategy must be None, 'convert_inf_to_zero' or "
                         f"'threshold_cut', not {marker_strategy!r}")
    group = codes_of(groups_of_cells, groups)
    n_all = len(group)
    x = cells.x[group >= 0]
    group = group[group >= 0]
    n_groups = len(groups)
    size = np.bincount(group, minlength=n_groups)[:, None]
    rest = len(group) - size
    sums = sums_by(x, group, n_groups)
    present = sums_by((x > 0).astype(float).tocsr(), group, n_groups)

    with np.errstate(divide="ignore", invalid="ignore"):
        fold_change = (np.log2(sums / size + 1)
                       - np.log2((sums.sum(axis=0) - sums) / rest + 1))
        inside = np.round(present / size, 3)
        outside = np.round((present.sum(axis=0) - present) / rest, 3)
    candidate = ((np.maximum(inside, outside) >= 0.1) & (fold_change > 0)
                 & (fold_change >= logfc_threshold)
                 & (size >= 3) & (rest >= 3))
    tested = np.flatnonzero(candidate.any(axis=0))
    p_values = np.full(sums.shape, np.nan)
    if len(tested):
        used = x[:, tested].tocsc()
        if test == "wilcox":
            p_values[:, tested] = _wilcoxon(used, group, size, rest)
        else:
            p_values[:, tested] = _by_gene(used, group, candidate[:, tested], test)
        for i in np.flatnonzero(size[:, 0] / n_all >= _BIG_GROUP):
            if marker_strategy == "threshold_cut":
                inside_i = np.flatnonzero(group == i)
                limit = math.floor(n_all * _BIG_GROUP)
                if len(inside_i) > limit:
                    inside_i = inside_i[sample_of_r(len(inside_i), limit)]
                kept = np.concatenate([inside_i, np.flatnonzero(group != i)])
                side = (group[kept] != i).astype(int)
                sizes = np.bincount(side)[:, None]
                p_values[i, tested] = (
                    _wilcoxon(used[kept], side, sizes, sizes[::-1])
                    if test == "wilcox" else
                    _by_gene(used[kept], side, candidate[[i], :][:, tested], test))[0]

    result = {}
    for i, name in enumerate(groups):
        genes = np.flatnonzero(candidate[i])
        table = pd.DataFrame({
            "p_val": p_values[i, genes],
            "log2_fold_change": fold_change[i, genes],
            "pct_1": inside[i, genes],
            "pct_2": outside[i, genes],
        }, index=cells.genes[genes])
        table = table[table["p_val"] != NOT_TESTED]
        if marker_strategy == "convert_inf_to_zero":
            table["p_val"] = table["p_val"].fillna(0)
        table["p_val_adj"] = np.minimum(table["p_val"] * len(cells.genes), 1)
        table = table[table["p_val_adj"] < p_val_adj]
        by_p_value = (table["p_val_adj"], -table["log2_fold_change"])
        first, second = (by_p_value if ordering_strategy == "pvalue_foldchange"
                         else by_p_value[::-1])
        result[name] = table.iloc[np.lexsort((table["p_val"], second, first))]
    return result


def _by_gene(x, group, candidate, test):
    """p-values of the other tests, for the candidate genes of each group."""
    size = np.bincount(group)
    n_groups = len(size)
    p_values = np.full(candidate.shape, np.nan)
    for gene in range(x.shape[1]):
        part = slice(x.indptr[gene], x.indptr[gene + 1])
        values, position = np.unique(np.append(x.data[part], 0), return_inverse=True)
        cells = np.zeros((n_groups, len(values)))
        np.add.at(cells, (group[x.indices[part]], position[:-1]), 1)
        cells[:, position[-1]] += size - cells.sum(axis=1)
        for i in np.flatnonzero(candidate[:, gene]):  # it can have fewer groups
            rest = cells.sum(axis=0) - cells[i]
            present = cells[i] + rest > 0
            p_values[i, gene] = TESTS[test](values[present], cells[i][present],
                                            rest[present])
    return p_values


def sample_of_r(n, size):
    """The positions that sample(n, size) takes in R after set.seed(1)."""
    seed, state = 1, []
    for i in range(50 + 625):
        seed = (69069 * seed + 1) % 2**32
        if i > 50:
            state.append(seed)
    generator = np.random.MT19937()
    generator.state = {"bit_generator": "MT19937",
                       "state": {"key": np.array(state, np.uint32), "pos": 624}}
    positions, result = np.arange(n), np.empty(size, int)
    for i in range(size):
        bits, chosen = math.ceil(math.log2(n)), n
        while chosen >= n:
            chosen = 0
            for _ in range(0, bits + 1, 16):
                chosen = 65536 * chosen + (int(generator.random_raw()) >> 16)
            chosen &= (1 << bits) - 1
        n -= 1
        result[i] = positions[chosen]
        positions[chosen] = positions[n]
    return result


def _wilcoxon(x, group, size, rest):
    """Two-sided p-values of the rank sum test, with ties and continuity
    corrections, for each group (rows) against the rest and each gene of x."""
    n, n_genes = x.shape
    n_groups = len(size)
    gene = np.repeat(np.arange(n_genes), np.diff(x.indptr))
    order = np.lexsort((x.data, gene))
    values, code = x.data[order], group[x.indices[order]]

    # Ranks of the values that are not zero. The zeros are between the negative
    # and the positive ones, all of them with the same rank.
    not_zero = np.diff(x.indptr)
    zeros = n - not_zero
    negative = np.bincount(gene[values < 0], minlength=n_genes)
    position = np.arange(len(values)) - x.indptr[gene]
    position = position + np.where(values > 0, zeros[gene], 0)
    is_first = np.ones(len(values), bool)
    is_first[1:] = (values[1:] != values[:-1]) | (gene[1:] != gene[:-1])
    first = np.flatnonzero(is_first)
    ties = np.diff(np.append(first, len(values))).astype(float)
    rank = np.repeat(position[first] + (ties + 1) / 2, ties.astype(int))

    cell = code * n_genes + gene
    rank_sum = np.bincount(cell, rank, n_groups * n_genes).reshape(n_groups, -1)
    used = np.bincount(cell, minlength=n_groups * n_genes).reshape(n_groups, -1)
    rank_sum += (size - used) * (negative + (zeros + 1) / 2)
    tied = np.bincount(gene[first], ties * (ties + 1) * (ties - 1), n_genes)
    zeros = zeros.astype(float)
    tied += zeros * (zeros + 1) * (zeros - 1)

    n_1, n_2, n = size.astype(float), rest.astype(float), float(n)
    u = n_1 * n_2 + n_1 * (n_1 + 1) / 2 - rank_sum
    variance = n_1 * n_2 * (n + 1) / 12 * (1 - tied / (n * (n + 1) * (n - 1)))
    with np.errstate(divide="ignore", invalid="ignore"):
        lower = (u + 0.5 - n_1 * n_2 / 2) / np.sqrt(variance)
        upper = (u - 0.5 - n_1 * n_2 / 2) / np.sqrt(variance)
    tail = np.minimum(np.where(lower <= -_R_TAIL_LIMIT, 0, ndtr(lower)),
                      np.where(upper >= _R_TAIL_LIMIT, 0, ndtr(-upper)))
    return np.minimum(2 * tail, 1)


def select_markers(markers, reference, minimum_markers=4,
                   min_delta_cor_threshold=0.05, percentile_markers_min_corr=None):
    """Minimum correlation strategy.

    It adds one marker of each group at a time, and keeps them up to the last one
    that lowers the mean correlation between the groups of the reference by
    min_delta_cor_threshold or more. The first minimum_markers of each group are
    always used. If percentile_markers_min_corr is given, it keeps them up to the
    last one with a correlation inside that percentile.
    """
    lists = [list(table.index) for table in markers.values()]
    added = [(turn, genes[turn]) for turn in range(max(map(len, lists), default=0))
             for genes in lists if turn < len(genes)]
    if not added:
        return []
    genes = [gene for _, gene in added]
    correlation = _joint_correlations(reference.loc[genes].to_numpy())
    # As in R, it is absolute only after the minimum markers.
    after = np.array([turn >= minimum_markers for turn, _ in added])
    correlation[after] = np.abs(correlation[after])

    if percentile_markers_min_corr is not None:
        _check_percentile("percentile_markers_min_corr", percentile_markers_min_corr)
        limit = np.nanquantile(correlation, percentile_markers_min_corr)
        optimum = np.flatnonzero(correlation <= limit)[-1] + 1
    else:
        optimum = sum(min(len(genes), minimum_markers) for genes in lists)
        smallest = 1.0
        for i in np.flatnonzero(after):
            gain = smallest - correlation[i]
            if gain > 0 and gain >= min_delta_cor_threshold:
                smallest, optimum = correlation[i], i + 1
    return list(dict.fromkeys(genes[:optimum]))


def joint_correlation(profiles):
    """Mean correlation between the columns."""
    return _joint_correlations(profiles)[-1]


def _joint_correlations(profiles):
    """Mean correlation between the columns for the first 1, 2, ... rows."""
    k = profiles.shape[1]
    x = profiles - profiles.mean(axis=0)  # keeps the precision of the sums
    n = np.arange(1, len(x) + 1)[:, None, None]
    sums = np.cumsum(x, axis=0)
    products = np.cumsum(x[:, :, None] * x[:, None, :], axis=0)
    covariance = products - sums[:, :, None] * sums[:, None, :] / n
    variance = np.einsum("nii->ni", covariance)
    constant = variance <= 1e-12 * np.einsum("nii->ni", products)
    deviation = np.sqrt(np.where(constant, np.nan, variance))
    correlation = covariance / (deviation[:, :, None] * deviation[:, None, :])
    joint = (correlation.sum(axis=(1, 2)) - k) / (k * k - k)
    joint[0] = 0
    return joint


def _check_percentile(name, value):
    if not 0 < value <= 1:
        raise ValueError(f"{name} must be in (0, 1], not {value}")


def markers_of_level(cells, groups_of_cells, reference, options, *,
                     use_min_cor_strategy, delete_shared_internal_markers,
                     filter_markers=(), shared_level_markers=(),
                     global_markers=None, ordering_strategy="pvalue_foldchange"):
    """The final markers of the level, and the ones of each group."""
    groups = list(reference.columns)
    tables = markers_of(cells, groups_of_cells, groups, options["logfc_threshold"],
                        options["p_val_adj"], ordering_strategy, options["test"],
                        options["marker_strategy"])
    tables = {name: table for name, table in tables.items() if len(table)}
    if not tables:
        raise ValueError("There are no marker genes for the groups "
                         f"{groups}. Consider a smaller logfc_threshold. The "
                         f"current value is: {options['logfc_threshold']}")
    tables = {name: table[~table.index.isin(list(shared_level_markers))]
              for name, table in tables.items()}
    if delete_shared_internal_markers:
        genes = pd.Series([gene for table in tables.values() for gene in table.index])
        shared = genes[genes.duplicated()]
        tables = {name: table[~table.index.isin(shared)]
                  for name, table in tables.items()}
    tables = {name: table[~table.index.isin(list(filter_markers))]
              for name, table in tables.items()}

    if use_min_cor_strategy:
        used = tables
        if global_markers is not None and all(g in global_markers for g in groups):
            used = {g: global_markers[g][
                ~global_markers[g].index.isin(list(shared_level_markers))]
                for g in groups}
            tables = global_markers
        total = select_markers(used, reference, options["minimum_markers"],
                               options["min_delta_cor_threshold"],
                               options["percentile_markers_min_corr"])
    else:
        percentile = options["percentile_markers"]
        lists = tables.values()
        if percentile is not None:
            _check_percentile("percentile_markers", percentile)
            lists = [t[t["log2_fold_change"] >= t["log2_fold_change"].quantile(
                percentile)] for t in lists]
        total = list(dict.fromkeys(gene for t in lists for gene in t.index))
    if not total:
        raise ValueError("There are no marker genes left after removing the shared "
                         "and the filtered ones")
    return total, tables
