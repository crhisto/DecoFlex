[![Go](https://github.com/crhisto/DecoFlex/actions/workflows/go.yml/badge.svg)](https://github.com/crhisto/DecoFlex/actions/workflows/go.yml)

# DecoFlex in Go (DecoFlexGo)

Estimates the proportions of the cell types of bulk samples from single-cell data,
following a tree of cell types. It gives the same results as the R package,
[DecoFlexR](../DecoFlexR). It uses only the standard library and
[NMMFlexGo](https://github.com/crhisto/NMMFlex/tree/main/NMMFlexGo).

## Command

Go 1.22 or newer is required.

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

The tables can be separated by tabs or commas. Both counts and bulk have to be in the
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
| `FindMarkers`, `SelectMarkers` | Wilcoxon test, and minimum correlation strategy |
| `Evaluate` | Accuracy of the proportions |

`NewCells` builds the cells from a matrix in memory. `go doc -all .` in this folder
lists the options. What the R package has and this version does not is in the
[to-do list](../TODO.md).

## Tests

```bash
go test ./...
```

They compare the results with the ones of the R package in
[`reference_cases`](../reference_cases).
