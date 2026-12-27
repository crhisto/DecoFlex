"""Trees of cell types: written by hand or discovered from the data."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist

from ._cells import Cells, appearance
from .markers import joint_correlation, markers_of_level
from .reference import reference_of


@dataclass
class Clustering:
    """How discover_tree() divided a group. merges is the linkage of SciPy."""

    reference: pd.DataFrame  # genes x cell types
    merges: np.ndarray
    groups: pd.DataFrame  # genes x children


@dataclass
class Node:
    """A group of cell types. Without children, its cell types are separated in one
    step. parameters can change logfc_threshold, p_val_adj, minimum_markers,
    min_delta_cor_threshold or markers (a list of genes) for this node and the ones
    below. With deconvolute = False the group is not separated."""

    cell_types: list
    children: list = field(default_factory=list)
    name: str | None = None
    deconvolute: bool = True
    parameters: dict = field(default_factory=dict)
    joint_correlation: float | None = None  # between children, if discovered
    clustering: Clustering | None = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        if self.name is None:
            self.name = "+".join(self.cell_types)

    def __str__(self):
        if len(self.cell_types) == 1:
            return self.cell_types[0]
        parts = map(str, self.children) if self.children else self.cell_types
        return f"({','.join(parts)})"


def parse_tree(text):
    """Read a tree written as nested parentheses, like '((A1,A2),(B1,B2,B3),C)'."""
    tokens = re.findall(r"[(),]|[^(),]+", text.strip().rstrip(";"))
    tokens = [t.strip() for t in tokens if t.strip()]
    position = 0

    def node():
        nonlocal position
        if position >= len(tokens) or tokens[position] in "),":
            raise ValueError(f"The tree is not well written: {text}")
        token = tokens[position]
        position += 1
        if token != "(":
            return Node([token])
        children = [node()]
        while position < len(tokens) and tokens[position] == ",":
            position += 1
            children.append(node())
        if position >= len(tokens) or tokens[position] != ")":
            raise ValueError(f"The tree is not well written: {text}")
        position += 1
        types = [t for child in children for t in child.cell_types]
        is_leaf = all(len(child.cell_types) == 1 for child in children)
        return Node(types, [] if is_leaf else children)

    root = node()
    if position != len(tokens):
        raise ValueError(f"The tree is not well written: {text}")
    return root


PARAMETERS = ("logfc_threshold", "p_val_adj", "minimum_markers",
              "min_delta_cor_threshold", "markers")


def check_tree(node, known):
    unknown = [name for name in node.parameters if name not in PARAMETERS]
    if unknown:
        raise ValueError(f"These parameters of {node} do not exist: {unknown}")
    if len(set(node.cell_types)) != len(node.cell_types):
        raise ValueError(f"There are repeated cell types in {node}")
    missing = [t for t in node.cell_types if t not in known]
    if missing:
        raise ValueError(f"These cell types of the tree are not in the data: {missing}")
    if node.children:
        below = [t for child in node.children for t in child.cell_types]
        if len(node.children) < 2 or sorted(below) != sorted(node.cell_types):
            raise ValueError(f"The children of {node} must be two or more groups "
                             "with all its cell types")
        for child in node.children:
            check_tree(child, known)


def discover_tree(adata, cell_type, sample=None, cell_types=None,
                  distance_method="euclidean", hclust_method="average",
                  min_size_leaf=3, max_k=3, number_clusters_one_celltype=1,
                  filter_main_markers=True, use_min_cor_strategy=True,
                  delete_shared_internal_markers=False, logfc_threshold=2.0,
                  p_val_adj=0.05):
    """Find the tree by hierarchical clustering of the reference profiles.

    At each level it tries from 2 to max_k groups and keeps the number with the
    lowest correlation between their profiles. The names of the distances and of the
    clustering methods are the ones of SciPy. Groups with min_size_leaf cell types
    or more are divided again. At most number_clusters_one_celltype groups of a
    level can have only one cell type.
    """
    cells = Cells.from_anndata(adata, cell_type, sample)
    types = appearance(cells.types) if cell_types is None else list(cell_types)
    cells = cells.keep(cells=np.isin(cells.types.astype(str), types))
    reference = reference_of(cells, cells.types, types, "basis.mvw")
    if filter_main_markers:
        options = {"logfc_threshold": logfc_threshold, "p_val_adj": p_val_adj,
                   "minimum_markers": 4, "min_delta_cor_threshold": 0.05,
                   "percentile_markers_min_corr": None, "percentile_markers": None,
                   "test": "wilcox", "marker_strategy": None}
        markers, _ = markers_of_level(
            cells, cells.types, reference, options,
            use_min_cor_strategy=use_min_cor_strategy,
            delete_shared_internal_markers=delete_shared_internal_markers)
        reference = reference.loc[markers]
        cells = cells.keep(genes=markers)

    def divide(reference):
        names = list(reference.columns)
        merges = linkage_of(reference, distance_method, hclust_method)
        best = None
        for k in range(2, min(max_k, len(names) - 1) + 1):
            groups = cluster(names, merges, k)
            if sum(len(g) == 1 for g in groups) > number_clusters_one_celltype:
                continue
            group_of = {t: str(i) for i, g in enumerate(groups) for t in g}
            labels = np.array([group_of.get(t) for t in cells.types], object)
            profiles = reference_of(cells, labels, appearance(labels), "basis.mvw")
            value = joint_correlation(profiles.to_numpy())
            if value < (1 if best is None else best[0]):
                best = value, groups, profiles
        if best is None:
            raise ValueError(f"The cell types {names} can not be divided with these "
                             "parameters. Try another value of "
                             "number_clusters_one_celltype")
        value, groups, profiles = best
        children = [
            divide(reference_of(cells, cells.types, group, "basis.mvw"))
            if len(group) >= min_size_leaf else Node(group) for group in groups]
        profiles = profiles[[str(i) for i in range(len(groups))]]
        profiles.columns = [child.name for child in children]
        return Node(names, children, joint_correlation=value,
                    clustering=Clustering(reference, merges, profiles))

    return divide(reference)


def linkage_of(reference, distance_method, hclust_method):
    """Clustering of the columns by their correlations with all the columns."""
    correlation = np.corrcoef(reference.to_numpy(), rowvar=False)
    return linkage(pdist(correlation, distance_method), hclust_method)


def cluster(names, merges, k):
    """The names in k groups, in the order of their first ones."""
    n = len(names)
    groups = {i: [i] for i in range(n)}
    for step, (a, b) in enumerate(merges[: n - k, :2].astype(int)):
        groups[n + step] = sorted(groups.pop(a) + groups.pop(b))
    return [[names[i] for i in g] for g in sorted(groups.values())]
