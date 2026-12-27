"""Deconvolution of bulk data, in one step or following a tree."""

from __future__ import annotations

import contextlib
import io
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from NMMFlex.factorization import factorization

from ._cells import Cells, appearance
from .markers import markers_of_level
from .metrics import evaluate
from .reference import pseudo_bulk, reference_of
from .tree import check_tree, parse_tree


@dataclass
class Level:
    """Result of one node of the tree. The data frames have cell types or groups in
    rows and samples in columns."""

    proportions: pd.DataFrame  # final proportions of the cell types below
    relative: pd.DataFrame  # proportions of the groups inside this node
    markers: list  # genes used in the deconvolution
    markers_by_group: dict  # table of candidates of each group
    children: dict = field(default_factory=dict)
    metrics: dict | None = None  # of `relative`, if the truth is given
    history: pd.DataFrame | None = None  # divergence of each iteration


def deconvolve(bulk, reference, markers=None, max_iterations=10000,
               delta_threshold=1e-10):
    """Proportions (cell types x samples) of a bulk data frame (genes x samples).

    reference has genes in rows and cell types in columns, in the same scale as the
    bulk data. Without markers, all the genes in both are used. A sample without
    expression in them has NaN proportions.
    """
    return _deconvolve(bulk, reference, markers, max_iterations, delta_threshold)[0]


def _deconvolve(bulk, reference, markers, max_iterations, delta_threshold):
    genes = bulk.index.intersection(reference.index, sort=False)
    if len(genes) == 0:
        raise ValueError("The bulk data and the reference do not have any gene in "
                         "common")
    if markers is not None:
        genes = genes[genes.isin(list(markers))]
        if len(genes) == 0:
            raise ValueError("None of the markers is in the bulk data")
    model = factorization()
    with contextlib.redirect_stdout(io.StringIO()):
        result = model.run_deconvolution_multiple(
            x_matrix=bulk.loc[genes].astype(float), y_matrix=None, z_matrix=None,
            k=reference.shape[1], alpha=0.0, beta=0.0,
            delta_threshold=delta_threshold, max_iterations=max_iterations,
            proportion_constraint_h=True, fixed_w=reference.loc[genes],
            verbose=False)
    h = np.asarray(result.h)
    # NMMFlex marks the empty samples with -1.
    return pd.DataFrame(np.where(h < 0, np.nan, h), index=reference.columns,
                        columns=bulk.columns), result.running_info


def deconvolve_tree(
    bulk, adata, tree, cell_type, sample=None, *,
    reference_type="basis.mvw", include_other_branches=False,
    use_min_cor_strategy=True, delete_shared_level_markers=False,
    delete_shared_internal_markers=False, use_global_markers=False,
    deconvolute_just_top=False, filter_markers=(), logfc_threshold=2.0,
    p_val_adj=0.05, ordering_strategy="pvalue_foldchange", minimum_markers=4,
    min_delta_cor_threshold=0.05, percentile_markers=None,
    percentile_markers_min_corr=None, test="wilcox", marker_strategy=None,
    max_iterations=10000, delta_threshold=1e-10, truth=None,
):
    """Deconvolution of a bulk data frame (genes x samples) that follows a tree.

    Each node of the tree separates its groups with a reference and markers of its
    own, and the proportions are multiplied down the tree.

    adata: AnnData with the counts of the cells, in the same scale as the bulk data.
    tree: a Node, or text for parse_tree().
    cell_type, sample: columns of adata.obs.
    reference_type: 'basis.mvw' or 'basis', see build_reference().
    include_other_branches: add the cell types of the other branches to the
        reference of each level below the root, since the bulk data still has them.
    use_min_cor_strategy: choose the markers with select_markers(). If not, all of
        them are used, or the percentile_markers with the highest fold change.
    delete_shared_level_markers: do not use below a level the markers that different
        groups of it share.
    delete_shared_internal_markers: do not use markers of several groups of a level.
    use_global_markers: the last levels choose their markers from the ones found
        when all the cell types are compared.
    truth: true proportions (cell types x samples), to evaluate each level.

    The rest of the options are the ones of find_markers(), select_markers() and
    deconvolve(). Returns the Level of the root.
    """
    if ordering_strategy not in ("pvalue_foldchange", "foldchange_pvalue"):
        raise ValueError("ordering_strategy must be 'pvalue_foldchange' or "
                         f"'foldchange_pvalue', not {ordering_strategy!r}")
    if isinstance(tree, str):
        tree = parse_tree(tree)
    cells = Cells.from_anndata(adata, cell_type, sample)
    check_tree(tree, set(cells.types))
    options = {
        "logfc_threshold": logfc_threshold, "p_val_adj": p_val_adj,
        "minimum_markers": minimum_markers,
        "min_delta_cor_threshold": min_delta_cor_threshold,
        "percentile_markers": percentile_markers,
        "percentile_markers_min_corr": percentile_markers_min_corr,
        "test": test, "marker_strategy": marker_strategy, "markers": None,
    }
    global_markers, tree_markers = None, []

    def run(node, options, shared, parent):
        nonlocal global_markers, tree_markers
        options = {**options, **node.parameters}
        if node.children:
            group_of = {t: child.name for child in node.children
                        for t in child.cell_types}
            labels = np.array([group_of.get(t) for t in cells.types], object)
            # The order of the groups decides which markers are added first.
            groups = appearance(labels)
        else:
            labels, groups = cells.types, node.cell_types

        def markers_for(labels, groups, **others):
            reference = reference_of(cells, labels, groups, reference_type)
            return reference, markers_of_level(
                cells, labels, reference, options,
                use_min_cor_strategy=use_min_cor_strategy,
                delete_shared_internal_markers=delete_shared_internal_markers,
                filter_markers=filter_markers, ordering_strategy=ordering_strategy,
                **others)

        if parent is None and (use_global_markers or include_other_branches):
            _, (tree_markers, global_markers) = markers_for(cells.types,
                                                            node.cell_types)
        if options["markers"] is None:
            use_global = use_global_markers and not node.children
            reference, (markers, by_group) = markers_for(
                labels, groups, shared_level_markers=shared,
                global_markers=global_markers if use_global else None)
        else:
            reference = reference_of(cells, labels, groups, reference_type)
            markers, by_group = list(options["markers"]), {}

        others = [t for t in tree.cell_types if t not in node.cell_types]
        if include_other_branches and others:
            # Without them, their expression is assigned to the groups of the level.
            own = set(node.cell_types)
            mixed = np.array([label if t in own else t
                              for t, label in zip(cells.types, labels)], object)
            reference = reference_of(cells, mixed, [*groups, *others], reference_type)
            relative, history = _deconvolve(
                bulk, reference, {*markers, *tree_markers}, max_iterations,
                delta_threshold)
            relative = relative.loc[groups]
            # If no group is found in a sample, they share it.
            relative.loc[:, relative.sum(skipna=False) == 0] = 1.0
            relative = relative / relative.sum()
        else:
            relative, history = _deconvolve(bulk, reference, markers,
                                            max_iterations, delta_threshold)
        absolute = relative if parent is None else relative * parent
        level = Level(absolute, relative, markers, by_group, history=history)
        if truth is not None:
            inside = truth.loc[node.cell_types]
            inside = inside / inside.sum()
            if node.children:
                inside = pd.DataFrame({c.name: inside.loc[c.cell_types].sum()
                                       for c in node.children}).T
            level.metrics = evaluate(inside, relative)

        if deconvolute_just_top or not node.children:
            return level
        if delete_shared_level_markers:
            shared = shared | _markers_in_several_groups(
                cells, node, options, reference_type)
        complete = []
        for child in node.children:
            if not child.deconvolute:
                continue
            if len(child.cell_types) == 1:
                complete.append(absolute.loc[[child.name]].set_axis(child.cell_types))
            else:
                below = run(child, options, shared, absolute.loc[child.name])
                level.children[child.name] = below
                complete.append(below.proportions)
        if len(complete) == len(node.children):
            level.proportions = pd.concat(complete)
        return level

    return run(tree, options, frozenset(), None)


def _markers_in_several_groups(cells, node, options, reference_type):
    """Markers of the cell types of a group that are also markers in another."""
    seen, shared = set(), set()
    for child in node.children:
        if len(child.cell_types) > 1:
            reference = reference_of(cells, cells.types, sorted(child.cell_types),
                                     reference_type)
            markers, _ = markers_of_level(
                cells, cells.types, reference, options, use_min_cor_strategy=False,
                delete_shared_internal_markers=True)
            shared |= seen.intersection(markers)
            seen.update(markers)
    return shared


def simulate(adata, tree, cell_type, sample, **options):
    """Add up the cells of each sample and deconvolve the result. The cells of types
    that are not in the tree are also in the mixture, but not in the reference.

    options are the ones of deconvolve_tree(). Returns the Level of the root, the
    bulk data and the true proportions.
    """
    bulk, truth = pseudo_bulk(adata, cell_type, sample)
    result = deconvolve_tree(bulk, adata, tree, cell_type, sample, truth=truth,
                             **options)
    return result, bulk, truth
