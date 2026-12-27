// Package decoflex estimates the proportions of the cell types of bulk
// samples from single-cell data, following a tree of cell types. It gives the
// same results as DecoFlexR, and runs on NMMFlex.
package decoflex

import (
	"cmp"
	"errors"
	"fmt"
	"runtime"
	"slices"
	"sync"

	"github.com/crhisto/NMMFlex/NMMFlexGo"
)

// Table is a matrix with names.
type Table struct {
	Rows, Cols []string
	*nmmflex.Matrix
}

// NewTable returns a table of zeros.
func NewTable(rows, cols []string) *Table {
	return &Table{rows, cols, nmmflex.NewMatrix(len(rows), len(cols))}
}

// Select returns the rows and columns with those names, in that order. nil is
// all of them.
func (t *Table) Select(rows, cols []string) (*Table, error) {
	if rows == nil {
		rows = t.Rows
	}
	if cols == nil {
		cols = t.Cols
	}
	if missing := append(without(rows, t.Rows), without(cols, t.Cols)...); len(missing) > 0 {
		return nil, fmt.Errorf("decoflex: these names are not in the table: %q", missing)
	}
	row, col := positions(t.Rows), positions(t.Cols)
	out := NewTable(rows, cols)
	for i, r := range rows {
		from := t.Row(row[r])
		for j, c := range cols {
			out.Set(i, j, from[col[c]])
		}
	}
	return out, nil
}

func (t *Table) column(j int) []float64 {
	out := make([]float64, len(t.Rows))
	for i := range out {
		out[i] = t.At(i, j)
	}
	return out
}

// Cells holds the counts of the single cells, by gene: the counts of gene g
// that are not zero are Value[Start[g]:Start[g+1]], and Cell has the cell of
// each one. An empty type marks a cell without annotation.
type Cells struct {
	Genes          []string
	Types, Samples []string // of each cell
	Start          []int    // one more than genes
	Cell           []int32
	Value          []float64
}

// NewCells builds the cells from a matrix of genes x cells. Without samples
// (nil), all the cells are from the same one.
func NewCells(genes, types, samples []string, counts *nmmflex.Matrix) (*Cells, error) {
	if counts.Rows != len(genes) || counts.Cols != len(types) {
		return nil, fmt.Errorf("decoflex: the counts are %d x %d, but there are %d genes and %d types",
			counts.Rows, counts.Cols, len(genes), len(types))
	}
	c := &Cells{Genes: genes, Types: types, Samples: samples, Start: []int{0}}
	for g := range genes {
		for i, v := range counts.Row(g) {
			if v != 0 {
				c.Cell = append(c.Cell, int32(i))
				c.Value = append(c.Value, v)
			}
		}
		c.Start = append(c.Start, len(c.Cell))
	}
	return c, c.check()
}

func (c *Cells) check() error {
	if c.Samples == nil {
		c.Samples = make([]string, len(c.Types))
	}
	if len(c.Samples) != len(c.Types) {
		return fmt.Errorf("decoflex: there are %d samples for %d cells", len(c.Samples), len(c.Types))
	}
	if len(positions(c.Genes)) != len(c.Genes) {
		return errors.New("decoflex: there are repeated gene names")
	}
	return nil
}

// withGenes keeps those genes, in that order.
func (c *Cells) withGenes(genes []string) *Cells {
	position := positions(c.Genes)
	out := &Cells{Genes: genes, Types: c.Types, Samples: c.Samples, Start: []int{0}}
	for _, name := range genes {
		g := position[name]
		out.Cell = append(out.Cell, c.Cell[c.Start[g]:c.Start[g+1]]...)
		out.Value = append(out.Value, c.Value[c.Start[g]:c.Start[g+1]]...)
		out.Start = append(out.Start, len(out.Cell))
	}
	return out
}

func positions(names []string) map[string]int {
	out := make(map[string]int, len(names))
	for i, name := range names {
		out[name] = i
	}
	return out
}

// codes returns the position in groups of each value, or -1.
func codes(values, groups []string) []int {
	position := positions(groups)
	out := make([]int, len(values))
	for i, v := range values {
		if p, ok := position[v]; ok && v != "" {
			out[i] = p
		} else {
			out[i] = -1
		}
	}
	return out
}

// appearance returns the distinct values, in the order in which they appear.
func appearance(values []string) []string {
	var out []string
	seen := map[string]bool{"": true}
	for _, v := range values {
		if !seen[v] {
			seen[v] = true
			out = append(out, v)
		}
	}
	return out
}

// parallel splits 0..n among the threads. 0 threads is every CPU.
func parallel(n, threads int, do func(from, to int)) {
	if threads <= 0 {
		threads = runtime.GOMAXPROCS(0)
	}
	size := max((n+threads-1)/threads, 1)
	var wait sync.WaitGroup
	for from := 0; from < n; from += size {
		wait.Add(1)
		go func() {
			defer wait.Done()
			do(from, min(from+size, n))
		}()
	}
	wait.Wait()
}

func sorted[T cmp.Ordered](values []T) []T {
	out := slices.Clone(values)
	slices.Sort(out)
	return out
}

// quantile interpolates between the sorted values, as R does by default.
func quantile(values []float64, p float64) float64 {
	at := p * float64(len(values)-1)
	low := int(at)
	high := min(low+1, len(values)-1)
	return values[low] + (at-float64(low))*(values[high]-values[low])
}

func without(values, removed []string) []string {
	position := positions(removed)
	return slices.DeleteFunc(slices.Clone(values), func(v string) bool {
		_, ok := position[v]
		return ok
	})
}
