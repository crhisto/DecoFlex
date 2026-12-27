package decoflex

import (
	"cmp"
	"fmt"
	"math"
	"slices"
)

// R returns 0 for the tails of the normal distribution beyond this value, which
// decides the order of the genes with the smallest p-values.
const rTailLimit = 37.5193

// Marker is a gene with a higher expression in a group than in the rest.
type Marker struct {
	Gene           string
	PValue         float64
	PValueAdj      float64 // Bonferroni, with all the genes of the data
	Log2FoldChange float64
	Pct1, Pct2     float64 // cells that express it in the group and in the rest
}

// GroupMarkers has the markers of a group, in order.
type GroupMarkers struct {
	Group   string
	Markers []Marker
}

func (g GroupMarkers) genes() []string {
	out := make([]string, len(g.Markers))
	for i, m := range g.Markers {
		out[i] = m.Gene
	}
	return out
}

func (g GroupMarkers) remove(genes map[string]bool) GroupMarkers {
	return GroupMarkers{g.Group, slices.DeleteFunc(slices.Clone(g.Markers),
		func(m Marker) bool { return genes[m.Gene] })}
}

// MarkerStrategy is what to do in two special cases, with its name in R. By
// default, the genes without a p-value are not markers.
type MarkerStrategy string

const (
	// ConvertInfToZero takes as zero the p-values that can not be calculated.
	ConvertInfToZero MarkerStrategy = "convert_inf_to_zero"
	// ThresholdCut tests a sample of the cells of the groups that have 70% of them
	// or more. It is the same sample as in R.
	ThresholdCut MarkerStrategy = "threshold_cut"
)

// bigGroup is the part of the cells that a group must have to be sampled, and that
// is left of it.
const bigGroup = 0.7

// FindMarkers compares each cell type with the rest using the tests of Seurat with
// the same filters: the gene has to be in 10% of the cells of one of the sides. The
// values are used as they are, without normalization.
func FindMarkers(c *Cells, cellTypes []string, opts Options) ([]GroupMarkers, error) {
	if err := c.check(); err != nil {
		return nil, err
	}
	if err := opts.check(); err != nil {
		return nil, err
	}
	if cellTypes == nil {
		cellTypes = appearance(c.Types)
	}
	return findMarkers(c, c.Types, cellTypes, &opts), nil
}

func findMarkers(c *Cells, labels, groups []string, opts *Options) []GroupMarkers {
	group := codes(labels, groups)
	nGroups := len(groups)
	size, total := make([]float64, nGroups), 0.0
	for _, g := range group {
		if g >= 0 {
			size[g]++
			total++
		}
	}
	sampled, left := sampleBigGroup(group, size, total, opts.MarkerStrategy)
	found := make([][]Marker, len(c.Genes)*nGroups)
	parallel(len(c.Genes), opts.Threads, func(from, to int) {
		sums, present := make([]float64, nGroups), make([]float64, nGroups)
		var values, fewer []groupValue // fewer does not have the cells left out
		for gene := from; gene < to; gene++ {
			clear(sums)
			clear(present)
			values, fewer = values[:0], fewer[:0]
			sum, expressed := 0.0, 0.0
			for i := c.Start[gene]; i < c.Start[gene+1]; i++ {
				if g := group[c.Cell[i]]; g >= 0 {
					v := c.Value[i]
					values = append(values, groupValue{v, g})
					if left != nil && !left[c.Cell[i]] {
						fewer = append(fewer, groupValue{v, g})
					}
					sums[g] += v
					sum += v
					if v > 0 {
						present[g]++
						expressed++
					}
				}
			}
			var ranks *ranking
			for g := range nGroups {
				rest := total - size[g]
				if size[g] < 3 || rest < 3 {
					continue
				}
				m := Marker{Gene: c.Genes[gene],
					Log2FoldChange: math.Log2(sums[g]/size[g]+1) - math.Log2((sum-sums[g])/rest+1),
					Pct1:           round3(present[g] / size[g]),
					Pct2:           round3((expressed - present[g]) / rest)}
				if max(m.Pct1, m.Pct2) < 0.1 || m.Log2FoldChange <= 0 ||
					m.Log2FoldChange < opts.LogFCThreshold {
					continue
				}
				used, inside := values, size[g]
				if g == sampled {
					used, inside = fewer, math.Floor(total*bigGroup)
				}
				switch {
				case opts.Test != "" && opts.Test != Wilcoxon:
					m.PValue = newGeneValues(used, g, inside, rest).pValue(opts.Test)
				case g == sampled:
					m.PValue = rank(used, nGroups, inside+rest).pValue(g, inside, rest)
				default:
					if ranks == nil {
						ranks = rank(values, nGroups, total)
					}
					m.PValue = ranks.pValue(g, inside, rest)
				}
				if m.PValue == notTested {
					continue
				}
				if math.IsNaN(m.PValue) && opts.MarkerStrategy == ConvertInfToZero {
					m.PValue = 0
				}
				m.PValueAdj = min(m.PValue*float64(len(c.Genes)), 1)
				if m.PValueAdj < opts.PValueAdj {
					found[gene*nGroups+g] = []Marker{m}
				}
			}
		}
	})
	out := make([]GroupMarkers, nGroups)
	for g := range out {
		out[g].Group = groups[g]
		for gene := range c.Genes {
			out[g].Markers = append(out[g].Markers, found[gene*nGroups+g]...)
		}
		slices.SortStableFunc(out[g].Markers, func(a, b Marker) int {
			p := cmp.Compare(a.PValueAdj, b.PValueAdj)
			change := cmp.Compare(b.Log2FoldChange, a.Log2FoldChange)
			if opts.FoldChangeFirst {
				p, change = change, p
			}
			return cmp.Or(p, change, cmp.Compare(a.PValue, b.PValue))
		})
	}
	return out
}

// sampleBigGroup returns the group that has to be sampled, or -1, and the cells that
// are left out of it.
func sampleBigGroup(group []int, size []float64, total float64, strategy MarkerStrategy) (int, []bool) {
	limit := math.Floor(total * bigGroup)
	for g, n := range size {
		if strategy != ThresholdCut || n/total < bigGroup || n <= limit {
			continue
		}
		var cells []int
		left := make([]bool, len(group))
		for i, other := range group {
			if other == g {
				cells = append(cells, i)
				left[i] = true
			}
		}
		for _, i := range sampleOfR(len(cells), int(limit)) {
			left[cells[i]] = false
		}
		return g, left
	}
	return -1, nil
}

func round3(v float64) float64 { return math.RoundToEven(v*1000) / 1000 }

type groupValue struct {
	value float64
	group int
}

// ranking has what the rank sum test of a gene needs from its values.
type ranking struct {
	sums  []float64 // of the ranks of the values that are not zero
	count []float64 // of them
	zero  float64   // rank of the zeros
	tied  float64
	total float64
}

// rank uses that the zeros, which are not in values, have all the same rank.
func rank(values []groupValue, nGroups int, total float64) *ranking {
	slices.SortFunc(values, func(a, b groupValue) int { return cmp.Compare(a.value, b.value) })
	zeros := total - float64(len(values))
	r := &ranking{sums: make([]float64, nGroups), count: make([]float64, nGroups), total: total,
		tied: zeros * (zeros + 1) * (zeros - 1)}
	negative := 0.0
	for from := 0; from < len(values); {
		to := from + 1
		for to < len(values) && values[to].value == values[from].value {
			to++
		}
		ties, before := float64(to-from), float64(from)
		if values[from].value > 0 {
			before += zeros
		} else {
			negative += ties
		}
		r.tied += ties * (ties + 1) * (ties - 1)
		for _, v := range values[from:to] {
			r.sums[v.group] += before + (ties+1)/2
			r.count[v.group]++
		}
		from = to
	}
	r.zero = negative + (zeros+1)/2
	return r
}

// pValue is two-sided, with ties and continuity corrections.
func (r *ranking) pValue(group int, size, rest float64) float64 {
	n := r.total
	sum := r.sums[group] + (size-r.count[group])*r.zero
	u := size*rest + size*(size+1)/2 - sum
	sd := math.Sqrt(size * rest * (n + 1) / 12 * (1 - r.tied/(n*(n+1)*(n-1))))
	return min(2*min(tail(-(u+0.5-size*rest/2)/sd), tail((u-0.5-size*rest/2)/sd)), 1)
}

// tail is the probability of a normal value over z.
func tail(z float64) float64 {
	if z >= rTailLimit {
		return 0
	}
	return math.Erfc(z/math.Sqrt2) / 2
}

// SelectMarkers is the minimum correlation strategy. It adds one marker of each
// group at a time, and keeps them up to the last one that lowers the mean
// correlation between the groups of the reference by MinDeltaCorThreshold or
// more. The first MinimumMarkers of each group are always used. With
// PercentileMinCorr, it keeps them up to the last one with a correlation inside
// that percentile.
func SelectMarkers(groups []GroupMarkers, reference *Table, opts Options) ([]string, error) {
	var genes []string
	var turns []int
	for turn, more := 0, true; more; turn++ {
		more = false
		for _, g := range groups {
			if turn < len(g.Markers) {
				genes, turns, more = append(genes, g.Markers[turn].Gene), append(turns, turn), true
			}
		}
	}
	if len(genes) == 0 {
		return nil, nil
	}
	profiles, err := reference.Select(genes, nil)
	if err != nil {
		return nil, err
	}
	correlation := jointCorrelations(profiles)
	optimum := 0
	for _, turn := range turns {
		if turn < opts.MinimumMarkers {
			optimum++
		}
	}
	smallest := 1.0
	for i, turn := range turns {
		if turn < opts.MinimumMarkers {
			continue
		}
		correlation[i] = math.Abs(correlation[i])
		gain := smallest - correlation[i]
		if gain > 0 && gain >= opts.MinDeltaCorThreshold {
			smallest, optimum = correlation[i], i+1
		}
	}
	if p := opts.PercentileMinCorr; p != 0 {
		if err := checkPercentile("PercentileMinCorr", p); err != nil {
			return nil, err
		}
		known := slices.DeleteFunc(sorted(correlation), math.IsNaN)
		limit := quantile(known, p)
		for i, v := range correlation {
			if v <= limit {
				optimum = i + 1
			}
		}
	}
	return appearance(genes[:optimum]), nil
}

func checkPercentile(name string, value float64) error {
	if !(value > 0 && value <= 1) {
		return fmt.Errorf("decoflex: %s must be in (0, 1], not %v", name, value)
	}
	return nil
}

// jointCorrelations returns the mean correlation between the columns for the
// first 1, 2, ... rows.
func jointCorrelations(t *Table) []float64 {
	k := len(t.Cols)
	mean := make([]float64, k) // keeps the precision of the sums
	for i := range t.Rows {
		for a, v := range t.Row(i) {
			mean[a] += v / float64(len(t.Rows))
		}
	}
	out := make([]float64, len(t.Rows))
	sums, products, deviation := make([]float64, k), make([]float64, k*k), make([]float64, k)
	for i := range out {
		row := t.Row(i)
		for a, v := range row {
			sums[a] += v - mean[a]
			for b := range a + 1 {
				products[a*k+b] += (v - mean[a]) * (row[b] - mean[b])
			}
		}
		if i == 0 {
			continue
		}
		n, joint := float64(i+1), 0.0
		for a := range k {
			variance := products[a*k+a] - sums[a]*sums[a]/n
			if variance <= 1e-12*products[a*k+a] {
				variance = math.NaN()
			}
			deviation[a] = math.Sqrt(variance)
			for b := range a {
				joint += (products[a*k+b] - sums[a]*sums[b]/n) / (deviation[a] * deviation[b])
			}
		}
		out[i] = joint * 2 / float64(k*k-k)
	}
	return out
}

func jointCorrelation(t *Table) float64 {
	all := jointCorrelations(t)
	return all[len(all)-1]
}

// levelMarkers returns the final markers of a level and the ones of each group.
// shared has the ones to remove, and global the ones that the level uses instead
// of its own, if they have all its groups.
func levelMarkers(c *Cells, labels []string, reference *Table, opts *Options,
	shared map[string]bool, global []GroupMarkers) ([]string, []GroupMarkers, error) {
	tables := slices.DeleteFunc(findMarkers(c, labels, reference.Cols, opts),
		func(g GroupMarkers) bool { return len(g.Markers) == 0 })
	if len(tables) == 0 {
		return nil, nil, fmt.Errorf("decoflex: there are no marker genes for the groups %q. Consider a smaller LogFCThreshold. The current value is %v",
			reference.Cols, opts.LogFCThreshold)
	}
	repeated, seen := map[string]bool{}, map[string]bool{}
	for i := range tables {
		tables[i] = tables[i].remove(shared)
		for _, gene := range tables[i].genes() {
			repeated[gene] = seen[gene] && opts.DeleteSharedInternalMarkers
			seen[gene] = true
		}
	}
	for _, gene := range opts.FilterMarkers {
		repeated[gene] = true
	}
	for i := range tables {
		tables[i] = tables[i].remove(repeated)
	}

	var total []string
	if opts.AllMarkers {
		for _, g := range tables {
			if p := opts.PercentileMarkers; p != 0 && len(g.Markers) > 0 {
				if err := checkPercentile("PercentileMarkers", p); err != nil {
					return nil, nil, err
				}
				change := make([]float64, len(g.Markers))
				for i, m := range g.Markers {
					change[i] = m.Log2FoldChange
				}
				limit := quantile(sorted(change), p)
				g.Markers = slices.DeleteFunc(slices.Clone(g.Markers),
					func(m Marker) bool { return m.Log2FoldChange < limit })
			}
			total = append(total, g.genes()...)
		}
		total = appearance(total)
	} else {
		used := tables
		if chosen := chooseGroups(global, reference.Cols); chosen != nil {
			used, tables = nil, global
			for _, g := range chosen {
				used = append(used, g.remove(shared))
			}
		}
		var err error
		if total, err = SelectMarkers(used, reference, *opts); err != nil {
			return nil, nil, err
		}
	}
	if len(total) == 0 {
		return nil, nil, fmt.Errorf("decoflex: there are no marker genes left for the groups %q after removing the shared and the filtered ones",
			reference.Cols)
	}
	return total, tables, nil
}

// chooseGroups returns nil if one of the groups does not have markers.
func chooseGroups(global []GroupMarkers, groups []string) []GroupMarkers {
	var out []GroupMarkers
	for _, name := range groups {
		i := slices.IndexFunc(global, func(g GroupMarkers) bool { return g.Group == name })
		if i < 0 {
			return nil
		}
		out = append(out, global[i])
	}
	return out
}
