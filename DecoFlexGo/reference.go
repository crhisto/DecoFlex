package decoflex

import (
	"fmt"
	"math"
	"slices"
)

// ReferenceType is the way of building the profiles of the cell types.
type ReferenceType int

const (
	// BasisMVW divides each gene by its maximal variance between cell types
	// before building the profiles.
	BasisMVW ReferenceType = iota
	Basis
)

// BuildReference returns the mean expression profile (genes x cell types) of
// each cell type, as in SCDC. Without cellTypes (nil), it uses all of them.
func BuildReference(c *Cells, cellTypes []string, kind ReferenceType) (*Table, error) {
	if err := c.check(); err != nil {
		return nil, err
	}
	if cellTypes == nil {
		cellTypes = appearance(c.Types)
	}
	return referenceOf(c, c.Types, cellTypes, kind, nil, 0)
}

// BuildReferenceWithSizes is like BuildReference with the given sizes of the cells
// of each type, instead of the mean of their total expression.
func BuildReferenceWithSizes(c *Cells, cellTypes []string, kind ReferenceType, sizes map[string]float64) (*Table, error) {
	if err := c.check(); err != nil {
		return nil, err
	}
	if cellTypes == nil {
		cellTypes = appearance(c.Types)
	}
	own := make([]float64, len(cellTypes))
	for i, t := range cellTypes {
		if own[i] = sizes[t]; !(own[i] > 0) {
			return nil, fmt.Errorf("decoflex: the size of the cells of %q has to be positive", t)
		}
	}
	return referenceOf(c, c.Types, cellTypes, kind, own, 0)
}

func referenceOf(c *Cells, labels, groups []string, kind ReferenceType, ownSizes []float64, threads int) (*Table, error) {
	group := codes(labels, groups)
	var used []string
	for i, g := range group {
		if g >= 0 && !slices.Contains(used, c.Samples[i]) {
			used = append(used, c.Samples[i])
		}
	}
	nGroups, nSamples := len(groups), len(used)
	sample := make([]int, len(labels))
	for i, s := range c.Samples {
		sample[i] = slices.Index(used, s)
	}

	// The cells are added by pairs of group and sample.
	nPairs := nGroups * nSamples
	pair := make([]int, len(labels))
	nCells := make([]float64, nPairs)
	present := make([]bool, nGroups)
	for i, g := range group {
		pair[i] = -1
		if g >= 0 {
			pair[i] = g*nSamples + sample[i]
			nCells[pair[i]]++
			present[g] = true
		}
	}
	if g := slices.Index(present, false); g >= 0 {
		return nil, fmt.Errorf("decoflex: there are no cells of %q", groups[g])
	}

	nGenes := len(c.Genes)
	sums := make([]float64, nGenes*nPairs)
	largest := make([]float64, nGenes*nSamples) // variance between the groups
	expressed := make([]bool, nGenes)
	parallel(nGenes, threads, func(from, to int) {
		squares := make([]float64, nPairs)
		for gene := from; gene < to; gene++ {
			sum := sums[gene*nPairs : (gene+1)*nPairs]
			clear(squares)
			for i := c.Start[gene]; i < c.Start[gene+1]; i++ {
				if p := pair[c.Cell[i]]; p >= 0 {
					sum[p] += c.Value[i]
					squares[p] += c.Value[i] * c.Value[i]
				}
			}
			for p, s := range sum {
				expressed[gene] = expressed[gene] || s > 0
				n := nCells[p]
				if n < 2 { // a single cell does not have variance
					continue
				}
				variance := squares[p] - s*s/n
				// Constant genes can leave a rounding error instead of zero.
				if variance/(n-1) > 1e-12*squares[p] {
					at := gene*nSamples + p%nSamples
					largest[at] = max(largest[at], variance/(n-1))
				}
			}
		}
	})

	var genes []int
	for gene, is := range expressed {
		if is {
			genes = append(genes, gene)
		}
	}
	totals := make([]float64, nPairs)
	for _, gene := range genes {
		for p := range totals {
			totals[p] += sums[gene*nPairs+p]
		}
	}
	size := make([]float64, nGroups) // mean of the samples that have the group
	for g := range size {
		n := 0.0
		for p := g * nSamples; p < (g+1)*nSamples; p++ {
			if nCells[p] > 0 {
				size[g] += totals[p] / nCells[p]
				n++
			}
		}
		size[g] /= n
	}
	if ownSizes != nil {
		size = ownSizes
	}

	if kind == BasisMVW {
		clear(totals)
		for s := range nSamples {
			weight := varianceWeights(largest, genes, s, nSamples)
			for i, gene := range genes {
				for p := s; p < nPairs; p += nSamples {
					sums[gene*nPairs+p] /= weight[i]
					totals[p] += sums[gene*nPairs+p]
				}
			}
		}
	}

	names := make([]string, len(genes))
	out := NewTable(names, slices.Clone(groups))
	for i, gene := range genes {
		names[i] = c.Genes[gene]
		for g := range nGroups {
			sum, n := 0.0, 0.0
			for p := g * nSamples; p < (g+1)*nSamples; p++ {
				if v := sums[gene*nPairs+p] / totals[p]; !math.IsNaN(v) {
					sum += v * size[g]
					n++
				}
			}
			if n == 0 {
				return nil, fmt.Errorf("decoflex: the cells of %q do not have enough expression to build the reference", groups[g])
			}
			out.Set(i, g, sum/n)
		}
	}
	return out, nil
}

// varianceWeights returns the square root of the variances of a sample,
// relative to the median gene and limited to the quantiles 0.15 and 0.85.
func varianceWeights(largest []float64, genes []int, sample, nSamples int) []float64 {
	out := make([]float64, len(genes))
	for i, gene := range genes {
		out[i] = largest[gene*nSamples+sample]
	}
	ordered := sorted(out)
	middle := quantile(ordered, 0.5)
	if middle == 0 {
		middle = 1
	}
	low, high := quantile(ordered, 0.15), quantile(ordered, 0.85)
	if first := slices.IndexFunc(ordered, func(v float64) bool { return v > 0 }); first >= 0 {
		low = max(low, ordered[first])
	}
	for i, v := range out {
		out[i] = math.Sqrt(min(max(v, low), high) / middle)
	}
	return out
}

// PseudoBulk adds up the annotated cells of each sample. It returns the bulk
// data (genes x samples) and the true proportions (cell types x samples).
func PseudoBulk(c *Cells) (bulk, truth *Table, err error) {
	if err := c.check(); err != nil {
		return nil, nil, err
	}
	types := appearance(c.Types)
	typeOf := codes(c.Types, types)
	var samples []string
	sampleOf := make([]int, len(c.Types))
	for i, s := range c.Samples {
		sampleOf[i] = -1
		if typeOf[i] >= 0 {
			if !slices.Contains(samples, s) {
				samples = append(samples, s)
			}
			sampleOf[i] = slices.Index(samples, s)
		}
	}
	bulk, truth = NewTable(slices.Clone(c.Genes), samples), NewTable(types, samples)
	for g := range c.Genes {
		for i := c.Start[g]; i < c.Start[g+1]; i++ {
			if s := sampleOf[c.Cell[i]]; s >= 0 {
				bulk.Row(g)[s] += c.Value[i]
			}
		}
	}
	total := make([]float64, len(samples))
	for i, s := range sampleOf {
		if s >= 0 {
			truth.Row(typeOf[i])[s]++
			total[s]++
		}
	}
	for t := range types {
		for s := range samples {
			truth.Row(t)[s] /= total[s]
		}
	}
	return bulk, truth, nil
}
