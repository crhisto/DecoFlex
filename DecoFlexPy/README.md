[![Python](https://github.com/crhisto/DecoFlex/actions/workflows/python.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/python.yml)

<br />
<div align="center">
    <img src="../images/DecoFlexPy.png" alt="DecoFlexPy" width="320" height="150">
</div>

# DecoFlex in Python (DecoFlexPy)

Estimates the proportions of the cell types of bulk samples from single-cell data,
following a tree of cell types. It gives the same results as the R package,
[DecoFlexR](../DecoFlexR), without needing R or Seurat, and runs on
[NMMFlex](https://github.com/crhisto/NMMFlex).

## Installation

Python 3.9 or newer is required.

```bash
pip install "git+https://github.com/crhisto/DecoFlex.git#subdirectory=DecoFlexPy"
```

The plots also need matplotlib (`pip install matplotlib`).

## Usage

The single cells are an [AnnData](https://anndata.readthedocs.io) object with the
counts, and the bulk data is a data frame with genes in rows and samples in columns.
Both have to be in the same scale: do not normalize or transform only one of them.

```python
import anndata
import pandas as pd

import decoflex

cells = anndata.read_h5ad("cells.h5ad")
bulk = pd.read_csv("bulk.tsv", sep="\t", index_col=0)

# "type" and "sample" are columns of cells.obs.
result = decoflex.deconvolve_tree(
    bulk, cells, "((A1,A2,A3),(B1,B2),C1)", "type", "sample",
    include_other_branches=True, logfc_threshold=1)

print(result.proportions)  # cell types x samples
print(result.markers)  # genes that separate the groups of the first level
print(result.children["B1+B2"].relative)  # proportions inside a group
```

Without a tree, it can be found from the data:

```python
tree = decoflex.discover_tree(cells, "type", "sample", logfc_threshold=1)
print(tree)
```

To check the accuracy, add up the cells of each sample and compare the result with the
true proportions:

```python
result, mixture, truth = decoflex.simulate(cells, tree, "type", "sample",
                                           logfc_threshold=1)
print(result.metrics["rmsd"], result.metrics["samples"])
```

| Function | What it does |
|---|---|
| `deconvolve_tree` | Deconvolution that follows a tree |
| `deconvolve` | Deconvolution in one step, with a reference |
| `simulate` | `deconvolve_tree` of the sum of the cells of each sample |
| `discover_tree`, `parse_tree` | Find a tree in the data, or read it from text |
| `build_reference`, `pseudo_bulk` | Profiles of the cell types, and sum of the cells |
| `find_markers`, `select_markers` | Tests of the genes, and minimum correlation strategy |
| `evaluate` | Accuracy of the proportions |
| `compare_conditions` | Cell types that change between two groups of samples |
| `grid_search_table` | Table with the results of the grid search of NMMFlex |

Use `help(decoflex.deconvolve_tree)` to see all the options. To change the options of
only one part of the tree, set `parameters` in a `Node`:

```python
tree = decoflex.parse_tree("((A1,A2,A3),(B1,B2),C1)")
tree.children[0].parameters = {"logfc_threshold": 0.5}
```

The markers can also be found with the other tests of Seurat, except MAST: `test="t"`,
`"bimod"`, `"negbinom"`, `"poisson"` or `"LR"`.

## Plots

Each function draws in the axes that it receives, or in a new figure, and returns the axes:

```python
from decoflex import plots

reference = decoflex.build_reference(cells, "type", "sample")
axes = plots.plot_dendrogram(reference, k=3)
axes.figure.savefig("dendrogram.pdf")
```

| Function | What it draws |
|---|---|
| `plot_dendrogram` | Clustering of the cell types, and the k groups where it is cut |
| `plot_correlations` | Correlations between the profiles of the cell types, with the similar ones together |
| `plot_convergence` | Divergence of each iteration, from the `history` of a level or the `running_info` of NMMFlex |
| `plot_grid_search` | Divergence for each alpha and beta, or its last change, from `grid_search_table` |

`plot_convergence` can draw only some `lines`, multiply Y and Z by `alpha` and `beta`, and
`zoom` in some iterations. Two other functions make more than one plot:

```python
tree = decoflex.discover_tree(cells, "type", "sample")
plots.plot_discovery(tree).savefig("tree.pdf")  # how each group was divided

# A PDF with the divergence of each model of the grid search of NMMFlex.
plots.save_convergence(results, "folder", scale=True, zoom=(0, 50))
```

## Differences with the R package

- The options have the same defaults and almost the same names. For example,
  `param.logfc.threshold` is `logfc_threshold`.
- The proportions are in a tree of `Level` objects, one for each node.
- The distances and the linkage methods of `discover_tree` have the names of SciPy.
- What it does not have is in the [to-do list](../TODO.md).

## Tests

```bash
pip install -e ".[dev]"
pytest
```

They compare the results with the ones of the R package in
[`reference_cases`](../reference_cases).
