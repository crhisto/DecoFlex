[![Rust](https://github.com/crhisto/DecoFlex/actions/workflows/rust.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/rust.yml)

# DecoFlex in Rust (DecoFlexRust)

Estimates the proportions of the cell types of bulk samples from single-cell data,
following a tree of cell types. It gives the same results as the R package,
[DecoFlexR](../DecoFlexR). It does not have unsafe code, and its only dependency is
[NMMFlexRust](https://github.com/crhisto/NMMFlex/tree/main/NMMFlexRust).

## Command

Rust 1.79 or newer is required ([rustup.rs](https://rustup.rs)).

```bash
cargo install --git https://github.com/crhisto/DecoFlex decoflex
```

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

The tables can be separated by tabs or commas. Both counts and bulk have to be in the
same scale: do not normalize or transform only one of them. There is an example of the
files in [`reference_cases`](../reference_cases).

## Library

```toml
[dependencies]
decoflex = { git = "https://github.com/crhisto/DecoFlex" }
```

The first build can take a few minutes, because cargo downloads the whole history of the
repositories of DecoFlex and NMMFlex.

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
| `find_markers`, `select_markers` | Wilcoxon test, and minimum correlation strategy |
| `evaluate` | Accuracy of the proportions |

`Cells::new` and `Cells::from_entries` build the cells from data in memory.
`cargo doc --open` in this folder shows the options. What the R package has and this
version does not is in the [to-do list](../TODO.md).

## Tests

```bash
cargo test --release
```

They compare the results with the ones of the R package in
[`reference_cases`](../reference_cases).
