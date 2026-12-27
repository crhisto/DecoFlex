[![R-CMD-check](https://github.com/crhisto/DecoFlex/actions/workflows/r_check.yaml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/r_check.yaml)
[![test-coverage](https://github.com/crhisto/DecoFlex/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/test-coverage.yaml)

<br />
<div align="center">
    <img src="https://raw.githubusercontent.com/crhisto/DecoFlex/main/images/DecoFlexR.png" alt="DecoFlexR" width="300" height="150">
</div>

# DecoFlex in R (DecoFlexR)

Estimates the proportions of the cell types of bulk samples from single-cell data,
following a tree of cell types. This is the reference version, and the versions in
[Python](https://github.com/crhisto/DecoFlex/tree/main/DecoFlexPy),
[Go](https://github.com/crhisto/DecoFlex/tree/main/DecoFlexGo) and
[Rust](https://github.com/crhisto/DecoFlex/tree/main/DecoFlexRust) are tested against its
results. It runs the Python package of
[NMMFlex](https://github.com/crhisto/NMMFlex) through `reticulate`.

```R
BiocManager::install("Biobase")
devtools::install_github("crhisto/DecoFlex", subdir = "DecoFlexR")
```

It also needs a Python environment with NMMFlex. The complete installation and the use of
the main functions are in the
[main README](https://github.com/crhisto/DecoFlex#prerequisite-setup).

## Usage

```R
library(DecoFlex)

# counts: matrix of genes x cells. pdata: data frame with a row for each cell.
cells <- getESET(counts, fdata = rownames(counts), pdata = pdata)

result <- run_deconvolution_tree_guided_recursive(
  bulk_data = bulk, single_cell_data_exp = cells, sub_clusters_var = "type",
  sample = "sample", hierarchy = hierarchy, include_other_branches = TRUE)

result$back_propagation_proportions_top_detailed
```

## Tests

```R
devtools::test()
```

The tests that need NMMFlex are skipped if it is not installed. After a change that is
meant to alter the results, run
[`reference_cases/generate.R`](https://github.com/crhisto/DecoFlex/blob/main/reference_cases/generate.R)
and update the other versions.
