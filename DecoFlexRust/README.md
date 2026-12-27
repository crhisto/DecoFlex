[![Rust](https://github.com/crhisto/DecoFlex/actions/workflows/rust.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/rust.yml)

<br />
<div align="center">
    <img src="../images/DecoFlexRust.png" alt="DecoFlexRust" width="395" height="150">
</div>

# DecoFlex in Rust (DecoFlexRust)

Estimates the proportions of the cell types of bulk samples from single-cell data,
following a tree of cell types. It gives the same results as the R package,
[DecoFlexR](../DecoFlexR). It does not have unsafe code or need C libraries, and runs on
[NMMFlexRust](https://github.com/crhisto/NMMFlex/tree/main/NMMFlexRust).

## Command

Rust 1.79 or newer is required ([rustup.rs](https://rustup.rs)).

```bash
cargo install --git https://github.com/crhisto/DecoFlex decoflex --features h5ad
```

The feature `h5ad` reads the files of [AnnData](https://anndata.readthedocs.io), and needs
Rust 1.89. Without it the command only reads files of text.

```bash
decoflex --counts counts.mtx --genes genes.txt --cells cells.tsv --type type --sample sample \
    --bulk bulk.tsv --tree "((A1,A2,A3),(B1,B2),C1)" --others --logfc 1 > proportions.tsv
```

Without `--tree`, it finds the tree in the data and writes it to the standard error.
`decoflex --help` lists the options.

| File | Content |
|---|---|
| `counts.mtx` | Counts of the cells in Matrix Market format: genes x cells |
| `genes.txt` | Names of the genes, one per line, in the order of the counts |
| `cells.tsv` | Table with header and one row per cell, in the order of the counts |
| `bulk.tsv` | Table with header: genes x samples |

The tables can be separated by tabs or commas, and all the files can be compressed with
gzip. An AnnData file can be used instead of the first three: `--h5ad cells.h5ad`, with
`--layer` if the counts are not in `X`. Both counts and bulk have to be in the
same scale: do not normalize or transform only one of them. There is an example of the
files in [`reference_cases`](../reference_cases).

## Library

```toml
[dependencies]
decoflex = { git = "https://github.com/crhisto/DecoFlex", features = ["h5ad", "pdf"] }
```

The features are optional: `h5ad` reads AnnData files, `plots` draws in SVG, and `pdf` has
the plots and converts them to PDF (it needs Rust 1.85). The first build can take a few
minutes, because cargo downloads the whole history of the repositories of DecoFlex and
NMMFlex.

```rust
use decoflex::{deconvolve_tree, Cells, Node, Options, Table};

fn main() -> Result<(), decoflex::Error> {
    let cells = Cells::read("counts.mtx", "genes.txt", "cells.tsv", "type", Some("sample"))?;
    let bulk = Table::read("bulk.tsv")?;
    let tree = Node::parse("((A1,A2,A3),(B1,B2),C1)")?;
    let options = Options {
        logfc_threshold: 1.0,
        include_other_branches: true,
        ..Default::default()
    };
    let result = deconvolve_tree(&bulk, &cells, &tree, None, &options)?;
    for (i, name) in result.proportions.rows.iter().enumerate() {
        println!("{name} {:?}", result.proportions.values.row(i));
    }
    Ok(())
}
```

| Function | What it does |
|---|---|
| `deconvolve_tree` | Deconvolution that follows a tree |
| `deconvolve` | Deconvolution in one step, with a reference |
| `simulate` | `deconvolve_tree` of the sum of the cells of each sample |
| `discover`, `Node::parse` | Find a tree in the data, or read it from text |
| `build_reference`, `pseudo_bulk` | Profiles of the cell types, and sum of the cells |
| `find_markers`, `select_markers` | Tests of the genes, and minimum correlation strategy |
| `evaluate` | Accuracy of the proportions |
| `compare_conditions` | Cell types that change between two groups of samples |
| `Cells::read_h5ad` | Cells of an AnnData file (feature `h5ad`) |
| `plots::dendrogram`, `plots::correlation_heatmap` | Clustering and correlations of the cell types (feature `plots`) |
| `plots::convergence`, `plots::grid_search` | Divergence of each iteration, and of a grid search (feature `plots`) |
| `plots::discovery` | How `discover` divided each group (feature `plots`) |
| `plots::save_convergence` | An SVG with the divergence of each model of a grid search (feature `plots`) |
| `plots::pdf` | Converts a plot to PDF (feature `pdf`) |

The plots are the text of an SVG file:

```rust
let (distance, method) = (Distance::default(), LinkageMethod::default());
let plot = decoflex::plots::dendrogram(&reference, Some(3), distance, method)?;
std::fs::write("dendrogram.svg", &plot)?;
std::fs::write("dendrogram.pdf", decoflex::plots::pdf(&plot)?)?;
```

`plots::ConvergenceOptions` has the lines to draw, the weights for Y and Z, and the zoom in
some iterations. `plots::grid_search` draws the divergence or its last change.

`Cells::new` and `Cells::from_entries` build the cells from data in memory.
`cargo doc --open` in this folder shows the options. What the R package has and this
version does not is in the [to-do list](../TODO.md).

## Tests

```bash
cargo test --release --all-features
```

They compare the results with the ones of the R package in
[`reference_cases`](../reference_cases).
