[![R-CMD-check](https://github.com/crhisto/DecoFlex/actions/workflows/r_check.yaml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/r_check.yaml)
[![test-coverage](https://github.com/crhisto/DecoFlex/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/test-coverage.yaml)
[![Python](https://github.com/crhisto/DecoFlex/actions/workflows/python.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/python.yml)
[![Go](https://github.com/crhisto/DecoFlex/actions/workflows/go.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/go.yml)
[![Rust](https://github.com/crhisto/DecoFlex/actions/workflows/rust.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/rust.yml)

<!-- Diagram with NMMFlex -->
<br />
<div align="center">
    <img src="images/DecoFlex.png" alt="Logo" width="300" height="150">
</div>

# DecoFlex

DecoFlex is an innovative deconvolution method for Omic data. It estimates the proportions of the cell types of bulk samples from single-cell data, and is available in [R](#decoflexr), [Python](#decoflexpy), [Go](#decoflexgo) and [Rust](#decoflexrust).

## Overview

A bulk sample, such as a piece of tissue, mixes the expression of all its cells. With a single-cell dataset, in which the type of each cell is known, DecoFlex finds how much of each cell type is in the sample. It does it step by step, following a tree: first it separates the groups of similar cell types, and then the types inside each group.

1. **Reference**: the profile of each cell type is calculated from the single cells.
2. **Tree**: the similar cell types are grouped. The tree can be given, or found from the data.
3. **Markers**: at each level of the tree, the genes that best separate its groups are selected.
4. **Deconvolution**: [NMMFlex](https://github.com/crhisto/NMMFlex) estimates the proportions of the groups with those genes, and each group is divided in the next level.

The R package can also join several types of data in one model, such as expression and methylation. In the other languages this is part of NMMFlex.

## Languages

All the versions have the same method and give the same results. The R package is the reference version. The ones in Python, Go and Rust are tested against its results, and do not need R.

| Version | When to use it | Single-cell data | Speed |
|---|---|---|---|
| [DecoFlexR](#decoflexr) | In R, with the complete set of functions. | `ExpressionSet` | Reference |
| [DecoFlexPy](#decoflexpy) | In Python, with the tools for single cells. | `AnnData` | 6 to 12 times faster than R |
| [DecoFlexGo](#decoflexgo) | As a command, or inside Go programs. | `.h5ad` or text files | 38 to 160 times faster |
| [DecoFlexRust](#decoflexrust) | As a command, or inside Rust programs. The fastest version. | `.h5ad` or text files | 53 to 160 times faster |

The examples below are the same deconvolution in each language: they find the tree in the single cells, and follow it to estimate the proportions of the bulk samples. They can be run in the folder [`reference_cases`](reference_cases), which has a small simulated dataset.

### DecoFlexR

<div align="center">
    <img src="images/DecoFlexR.png" alt="DecoFlexR" width="300" height="150">
</div>

The R package is the original version, and the one with all the functions. It works with sparse matrices in `ExpressionSet` objects of Biobase, and runs the Python version of NMMFlex through `reticulate`, so it also needs a [Python environment](DecoFlexR#prerequisite-setup).

```R
BiocManager::install("Biobase")
devtools::install_github("crhisto/DecoFlex", subdir = "DecoFlexR")
```

```R
library(DecoFlex)

counts <- as(Matrix::readMM("counts.mtx"), "CsparseMatrix")
pdata <- read.delim("cells.tsv", row.names = 1)
dimnames(counts) <- list(readLines("genes.txt"), rownames(pdata))
bulk <- as.matrix(read.delim("bulk.tsv", row.names = 1))

cells <- getESET(counts, fdata = rownames(counts), pdata = pdata)
tree <- calculate_best_cluster_global(cells, var_cell_type = "type", var_sample = "sample",
                                      param.logfc.threshold = 1)
result <- run_deconvolution_tree_guided_recursive(
  bulk_data = bulk, single_cell_data_exp = cells, sub_clusters_var = "type",
  sample = "sample", hierarchy = tree$tree_result$`1`,
  include_other_branches = TRUE, param.logfc.threshold = 1)
result$back_propagation_proportions_top_detailed
```

The [guide of DecoFlexR](DecoFlexR) has the complete installation, the main functions with their parameters, and recommendations.

### DecoFlexPy

<div align="center">
    <img src="images/DecoFlexPy.png" alt="DecoFlexPy" width="320" height="150">
</div>

The Python version works with `AnnData` objects, so it fits with Scanpy and the other Python tools for single cells. The proportions, markers and references are pandas data frames. It needs Python 3.9 or newer.

```bash
pip install "git+https://github.com/crhisto/DecoFlex.git#subdirectory=DecoFlexPy"
```

```python
import anndata
import pandas as pd

import decoflex

cells = anndata.read_h5ad("cells.h5ad")
bulk = pd.read_csv("bulk.tsv", sep="\t", index_col=0)

tree = decoflex.discover_tree(cells, "type", "sample", logfc_threshold=1)
result = decoflex.deconvolve_tree(bulk, cells, tree, "type", "sample",
                                  include_other_branches=True, logfc_threshold=1)
print(result.proportions)
```

The [guide of DecoFlexPy](DecoFlexPy) has the other functions, the plots and the differences with the R package.

### DecoFlexGo

<div align="center">
    <img src="images/DecoFlexGo.png" alt="DecoFlexGo" width="343" height="150">
</div>

The Go version is a command that reads files and writes a table, without writing any code, and also a library for Go programs. It does not need C libraries, so the command is a single file that is easy to copy to a server. It needs Go 1.25 or newer to be installed.

```bash
go install github.com/crhisto/DecoFlex/DecoFlexGo/cmd/decoflex@latest
```

```bash
decoflex -h5ad cells.h5ad -type type -sample sample -bulk bulk.tsv \
    -others -logfc 1 > proportions.tsv
```

The [guide of DecoFlexGo](DecoFlexGo) has the formats of the files, the library and the plots.

### DecoFlexRust

<div align="center">
    <img src="images/DecoFlexRust.png" alt="DecoFlexRust" width="395" height="150">
</div>

The Rust version is the fastest one and the one that needs the least memory. Like the Go version, it is a command and a library. It has no unsafe code and does not need C libraries. The command needs Rust 1.89 or newer to read `.h5ad` files, and 1.79 without them.

```bash
cargo install --git https://github.com/crhisto/DecoFlex decoflex --features h5ad
```

```bash
decoflex --h5ad cells.h5ad --type type --sample sample --bulk bulk.tsv \
    --others --logfc 1 > proportions.tsv
```

The [guide of DecoFlexRust](DecoFlexRust) has the formats of the files, the library and the plots.

## Main options

These options are in all the versions, with the style of each language:

| Option | R | Python | Go | Rust |
|---|---|---|---|---|
| Tree of cell types | `hierarchy` | `tree` | `-tree` | `--tree` |
| Include the other branches | `include_other_branches` | `include_other_branches` | `-others` | `--others` |
| Minimum log2 fold change (default: 2) | `param.logfc.threshold` | `logfc_threshold` | `-logfc` | `--logfc` |
| Marker test (default: Wilcoxon) | `test.use.value` | `test` | `-test` | `--test` |
| Reference without the variance | `reference_type = 'basis'` | `reference_type="basis"` | `-basis` | `--basis` |

- **Use the same scale for the bulk data and the single cells.** A mixture is the sum of the counts of its cells, so use counts for both, and not log-normalized values. The `X` matrix of many `.h5ad` files has log-normalized values, so check it before using it as counts.
- **Include the other branches.** The bulk data has all the cell types at every level, so without this option the expression of the missing ones is assigned to the groups of the level. It takes longer, but the proportions are closer to the real ones.
- **If there are no markers, reduce the minimum fold change.** This does not add all the genes above it, because the best ones are still selected.

## More about the versions

- [Benchmarks](BENCHMARKS.md): speed, memory and results of the four versions.
- [To-do list](TODO.md): what the other versions do not have, and what is pending.
- [Reference cases](reference_cases): the results of R that the other versions have to reproduce.

## DecoFlexRData

This package contains all the datasets that have been used in our related research paper.

## Vignettes: Exploring Data with Sample Analyses

`DecoFlex` has been designed and developed as a comprehensive tool for performing intricate analyses on various datasets. The vignettes examples provided below showcase some of the salient applications where `DecoFlex` has been successfully employed for deconvolution:

1. **Breast Cancer Data - Deconvolution of Methylation Core with Expression Data**: This case study provides a glimpse of how `DecoFlex` can navigate through complex breast cancer data, conducting a methylation core deconvolution with associated expression data. For a detailed walkthrough of the analysis, kindly refer to this [R Notebook](DecoFlexR/docs/articles/DecoFlex_breast_cancer_methylation_core.html).

2. **Thymus Cancer Case - T-cell–specific Lymphoma Analysis with Expression Core Deconvolution and Methylation**: Here, `DecoFlex` is employed to examine a dataset centered on T-cell–specific lymphoma in the thymus. The analysis explores a unique combination of expression core deconvolution and methylation analysis. For a comprehensive understanding of the analysis, please follow this [R Notebook](DecoFlexR/docs/articles/DecoFlex_thymus_tumor_NPM-ALK_expression_core.html).

These examples serve as an excellent primer to comprehend the capabilities of `DecoFlex` in handling complex omics data analyses. They could also act as a template for conducting your own unique analyses with your datasets. For any queries, feedback, or suggestions, please feel free to reach out to us.

## Tests and CI Pipeline

| Version | Folder | Tests |
|---|---|---|
| DecoFlexR | `DecoFlexR` | `devtools::test()` |
| DecoFlexPy | `DecoFlexPy` | `pytest` |
| DecoFlexGo | `DecoFlexGo` | `go test ./...` |
| DecoFlexRust | `DecoFlexRust` | `cargo test --release --all-features` |

GitHub Actions runs them after every change. For the R package it also runs `R CMD check`, measures the test coverage, and checks that the reference cases are still the results of R. For the other languages, it checks the code and runs the tests with the oldest and the newest supported versions of the language.

## Citing our Work
If this NMMF implementation proves valuable for your research or projects, we kindly ask you to cite our work in your publications, as per the following:
- Cardona, C., & Schweikert, G. et al (2024). DecoFlex: a flexible joined cell-type decomposition with multiomic epigenetic data. (Manuscript in the process of review for submission and forthcoming publication).

## Contributing
We warmly welcome contributions to the development of our NMMF algorithm implementation. If you discover any issues, have recommendations for enhancements, or wish to contribute new features, please feel free to open an issue or submit a pull request.

## Licensing
This project falls under the GNU General Public License (GPL). The full license text can be found within the [LICENSE](./LICENSE) file.

## Reach Out
Should you have any inquiries or require further assistance, we encourage you to get in touch:
- Crhistian Cardona: [crhisto@gmail.com](mailto:crhisto@gmail.com)

We truly appreciate your interest in our DecoFlex algorithm implementation and eagerly look forward to your feedback.

Happy coding!
