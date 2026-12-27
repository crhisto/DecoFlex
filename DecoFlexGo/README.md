[![Go](https://github.com/crhisto/DecoFlex/actions/workflows/go.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/go.yml)

<br />
<div align="center">
    <img src="../images/DecoFlexGo.png" alt="DecoFlexGo" width="343" height="150">
</div>

# DecoFlex in Go (DecoFlexGo)

Estimates the proportions of the cell types of bulk samples from single-cell data,
following a tree of cell types. It gives the same results as the R package,
[DecoFlexR](../DecoFlexR). It does not need C libraries, and runs on
[NMMFlexGo](https://github.com/crhisto/NMMFlex/tree/main/NMMFlexGo).

## Command

Go 1.25 or newer is required.

```bash
go install github.com/crhisto/DecoFlex/DecoFlexGo/cmd/decoflex@latest
```

```bash
decoflex -counts counts.mtx -genes genes.txt -cells cells.tsv -type type -sample sample \
    -bulk bulk.tsv -tree "((A1,A2,A3),(B1,B2),C1)" -others -logfc 1 > proportions.tsv
```

Without `-tree`, it finds the tree in the data and writes it to the standard error.
`decoflex -help` lists the options.

| File | Content |
|---|---|
| `counts.mtx` | Counts of the cells in Matrix Market format: genes x cells |
| `genes.txt` | Names of the genes, one per line, in the order of the counts |
| `cells.tsv` | Table with header and one row per cell, in the order of the counts |
| `bulk.tsv` | Table with header: genes x samples |

The tables can be separated by tabs or commas, and all the files can be compressed with
gzip. An [AnnData](https://anndata.readthedocs.io) file can be used instead of the first
three: `-h5ad cells.h5ad`, with `-layer` if the counts are not in `X`. Both counts and bulk have to be in the
same scale: do not normalize or transform only one of them. There is an example of the
files in [`reference_cases`](../reference_cases).

## Library

```bash
go get github.com/crhisto/DecoFlex/DecoFlexGo
```

```go
package main

import (
	"fmt"
	"log"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
)

func main() {
	cells, err := decoflex.ReadCells("counts.mtx", "genes.txt", "cells.tsv", "type", "sample")
	if err != nil {
		log.Fatal(err)
	}
	bulk, err := decoflex.ReadTable("bulk.tsv")
	if err != nil {
		log.Fatal(err)
	}
	tree, err := decoflex.ParseTree("((A1,A2,A3),(B1,B2),C1)")
	if err != nil {
		log.Fatal(err)
	}
	opts := decoflex.DefaultOptions()
	opts.LogFCThreshold = 1
	opts.IncludeOtherBranches = true
	result, err := decoflex.DeconvolveTree(bulk, cells, tree, nil, opts)
	if err != nil {
		log.Fatal(err)
	}
	for i, name := range result.Proportions.Rows {
		fmt.Println(name, result.Proportions.Row(i))
	}
}
```

| Function | What it does |
|---|---|
| `DeconvolveTree` | Deconvolution that follows a tree |
| `Deconvolve` | Deconvolution in one step, with a reference |
| `Simulate` | `DeconvolveTree` of the sum of the cells of each sample |
| `Discover`, `ParseTree` | Find a tree in the data, or read it from text |
| `BuildReference`, `PseudoBulk` | Profiles of the cell types, and sum of the cells |
| `FindMarkers`, `SelectMarkers` | Tests of the genes, and minimum correlation strategy |
| `Evaluate` | Accuracy of the proportions |
| `CompareConditions` | Cell types that change between two groups of samples |
| `h5ad.Read` | Cells of an AnnData file |
| `plots.Dendrogram`, `plots.Correlations` | Clustering and correlations of the cell types |
| `plots.Convergence`, `plots.GridSearch` | Divergence of each iteration, and of a grid search |
| `plots.Discovery` | How `Discover` divided each group |
| `plots.SaveConvergence` | A PDF with the divergence of each model of a grid search |

`h5ad` and `plots` are packages inside this one, and their libraries are only compiled if
they are used. The plots are saved with their method `Save`:

```go
plot, err := plots.Dendrogram(reference, 3, "", "")
if err != nil {
	log.Fatal(err)
}
err = plot.Save(12*vg.Centimeter, 10*vg.Centimeter, "dendrogram.pdf")
```

`plots.ConvergenceOptions` has the lines to draw, the weights for Y and Z, and the zoom in
some iterations. `plots.GridSearch` draws the divergence or its last change.

`NewCells` builds the cells from a matrix in memory. `go doc -all .` in this folder
lists the options. What the R package has and this version does not is in the
[to-do list](../TODO.md).

## Tests

```bash
go test ./...
```

They compare the results with the ones of the R package in
[`reference_cases`](../reference_cases).
