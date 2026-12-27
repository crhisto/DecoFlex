package decoflex

import (
	"errors"
	"fmt"
	"maps"
	"slices"

	"github.com/crhisto/NMMFlex/NMMFlexGo"
)

// Options controls DeconvolveTree. Start from DefaultOptions.
type Options struct {
	Reference ReferenceType
	// IncludeOtherBranches adds the cell types of the other branches to the
	// reference of each level below the root, since the bulk still has them.
	IncludeOtherBranches bool

	Markers        []string // used as they are, instead of finding them
	FilterMarkers  []string // genes that are never markers
	Test           Test     // Wilcoxon if it is empty
	MarkerStrategy MarkerStrategy
	LogFCThreshold float64
	PValueAdj      float64
	// FoldChangeFirst orders the markers by fold change and then by p-value.
	FoldChangeFirst bool

	// Minimum correlation strategy, see SelectMarkers.
	MinimumMarkers       int
	MinDeltaCorThreshold float64
	PercentileMinCorr    float64 // 0 does not use it

	// AllMarkers does not use the minimum correlation strategy, but all of them
	// or the PercentileMarkers with the highest fold change.
	AllMarkers        bool
	PercentileMarkers float64 // 0 does not use it

	// DeleteSharedLevelMarkers does not use below a level the markers that
	// different groups of it share.
	DeleteSharedLevelMarkers bool
	// DeleteSharedInternalMarkers does not use the markers of several groups of
	// a level.
	DeleteSharedInternalMarkers bool
	// UseGlobalMarkers makes the last levels choose their markers from the ones
	// found when all the cell types are compared.
	UseGlobalMarkers bool
	JustTop          bool // only the first level

	MaxIterations  int
	DeltaThreshold float64
	Threads        int // 0 uses every CPU; results do not depend on it
}

// DefaultOptions returns the defaults of the R package.
func DefaultOptions() Options {
	return Options{LogFCThreshold: 2, PValueAdj: 0.05, MinimumMarkers: 4,
		MinDeltaCorThreshold: 0.05, MaxIterations: 10000, DeltaThreshold: 1e-10}
}

func (o *Options) check() error {
	switch o.Test {
	case "", Wilcoxon, WelchT, Bimod, NegativeBinomial, Poisson, LogisticRegression:
	default:
		return fmt.Errorf("decoflex: the test %q does not exist", o.Test)
	}
	switch o.MarkerStrategy {
	case "", ConvertInfToZero, ThresholdCut:
	default:
		return fmt.Errorf("decoflex: the marker strategy %q does not exist", o.MarkerStrategy)
	}
	return nil
}

// Level is the result of one node of the tree. The tables are of cell types, or
// groups, x samples.
type Level struct {
	Name           string
	Proportions    *Table // final proportions of the cell types below
	Relative       *Table // proportions of the groups inside this node
	Markers        []string
	MarkersByGroup []GroupMarkers // candidates
	Children       []*Level       // the nodes with more than one cell type
	Metrics        *Metrics       // of Relative, if the truth is given
	History        []nmmflex.Step // divergence of each iteration
}

// Deconvolve returns the proportions (cell types x samples) of the bulk data
// (genes x samples), which has to be in the same scale as the reference. Without
// markers (nil), it uses all the genes in both. A sample without expression in
// them has NaN proportions.
func Deconvolve(bulk, reference *Table, markers []string, opts Options) (*Table, error) {
	proportions, _, err := deconvolve(bulk, reference, markers, opts)
	return proportions, err
}

func deconvolve(bulk, reference *Table, markers []string, opts Options) (*Table, []nmmflex.Step, error) {
	known := positions(reference.Rows)
	if markers != nil {
		chosen := map[string]int{}
		for _, gene := range markers {
			if _, ok := known[gene]; ok {
				chosen[gene] = 0
			}
		}
		known = chosen
	}
	genes := slices.DeleteFunc(slices.Clone(bulk.Rows), func(gene string) bool {
		_, ok := known[gene]
		return !ok
	})
	if len(genes) == 0 {
		return nil, nil, errors.New("decoflex: the bulk data does not have any gene of the reference or the markers")
	}
	w, err := reference.Select(genes, nil)
	if err != nil {
		return nil, nil, err
	}
	x, err := bulk.Select(genes, nil)
	if err != nil {
		return nil, nil, err
	}
	settings := nmmflex.DefaultOptions()
	settings.FixedW = w.Matrix
	settings.MaxIterations = opts.MaxIterations
	settings.DeltaThreshold = opts.DeltaThreshold
	settings.Threads = opts.Threads
	result, err := nmmflex.Deconvolve(x.Matrix, nil, nil, len(reference.Cols), settings)
	if err != nil {
		return nil, nil, err
	}
	return &Table{reference.Cols, bulk.Cols, result.H}, result.History, nil
}

// DeconvolveTree separates the groups of each node of the tree with a reference
// and markers of its own, and multiplies the proportions down the tree. The bulk
// data (genes x samples) has to be in the same scale as the cells. If the truth
// (cell types x samples) is not nil, it evaluates each level.
func DeconvolveTree(bulk *Table, c *Cells, tree *Node, truth *Table, opts Options) (*Level, error) {
	if err := c.check(); err != nil {
		return nil, err
	}
	if err := tree.check(appearance(c.Types)); err != nil {
		return nil, err
	}
	if err := opts.check(); err != nil {
		return nil, err
	}
	r := &run{bulk: bulk, cells: c, tree: tree, truth: truth}
	return r.level(tree, opts, map[string]bool{}, nil)
}

type run struct {
	bulk, truth *Table
	cells       *Cells
	tree        *Node
	global      []GroupMarkers // of all the cell types of the tree
	treeMarkers []string
}

func (r *run) level(node *Node, opts Options, shared map[string]bool, parent []float64) (*Level, error) {
	if node.Adjust != nil {
		node.Adjust(&opts)
	}
	c := r.cells
	labels, groups := c.Types, node.CellTypes
	if len(node.Children) > 0 {
		groupOf := map[string]string{}
		for _, child := range node.Children {
			for _, t := range child.CellTypes {
				groupOf[t] = child.Name
			}
		}
		labels = relabel(c.Types, groupOf)
		// The order of the groups decides which markers are added first.
		groups = appearance(labels)
	}

	var err error
	if parent == nil && (opts.UseGlobalMarkers || opts.IncludeOtherBranches) {
		all, err := referenceOf(c, c.Types, node.CellTypes, opts.Reference, nil, opts.Threads)
		if err != nil {
			return nil, err
		}
		if r.treeMarkers, r.global, err = levelMarkers(c, c.Types, all, &opts, nil, nil); err != nil {
			return nil, err
		}
	}
	reference, err := referenceOf(c, labels, groups, opts.Reference, nil, opts.Threads)
	if err != nil {
		return nil, err
	}
	level := &Level{Name: node.Name, Markers: opts.Markers}
	if level.Markers == nil {
		var global []GroupMarkers
		if opts.UseGlobalMarkers && len(node.Children) == 0 {
			global = r.global
		}
		level.Markers, level.MarkersByGroup, err = levelMarkers(c, labels, reference, &opts, shared, global)
		if err != nil {
			return nil, err
		}
	}

	others := without(r.tree.CellTypes, node.CellTypes)
	if opts.IncludeOtherBranches && len(others) > 0 {
		// Without them, their expression is assigned to the groups of the level.
		mixed := slices.Clone(labels)
		for i, t := range c.Types {
			if !slices.Contains(node.CellTypes, t) {
				mixed[i] = t
			}
		}
		reference, err = referenceOf(c, mixed, slices.Concat(groups, others), opts.Reference, nil, opts.Threads)
		if err != nil {
			return nil, err
		}
		all, history, err := deconvolve(r.bulk, reference, slices.Concat(level.Markers, r.treeMarkers), opts)
		if err != nil {
			return nil, err
		}
		level.History = history
		if level.Relative, err = all.Select(groups, nil); err != nil {
			return nil, err
		}
		level.Relative.toProportions()
	} else if level.Relative, level.History, err = deconvolve(r.bulk, reference, level.Markers, opts); err != nil {
		return nil, err
	}
	level.Proportions = level.Relative
	if parent != nil {
		level.Proportions = NewTable(groups, r.bulk.Cols)
		for g := range groups {
			for s, v := range level.Relative.Row(g) {
				level.Proportions.Set(g, s, v*parent[s])
			}
		}
	}
	if r.truth != nil {
		if level.Metrics, err = r.evaluate(node, level.Relative); err != nil {
			return nil, err
		}
	}

	if opts.JustTop || len(node.Children) == 0 {
		return level, nil
	}
	if opts.DeleteSharedLevelMarkers {
		more, err := r.markersInSeveralGroups(node, opts)
		if err != nil {
			return nil, err
		}
		shared = maps.Clone(shared)
		maps.Copy(shared, more)
	}
	// The cell types of a discovered group are not in the order of its children.
	complete := NewTable(slices.Clone(node.CellTypes), r.bulk.Cols)
	row, whole := 0, false
	for _, child := range node.Children {
		own := level.Proportions.Row(slices.Index(groups, child.Name))
		switch {
		case child.Whole:
			whole = true
		case len(child.CellTypes) == 1:
			complete.Rows[row] = child.CellTypes[0]
			copy(complete.Row(row), own)
		default:
			below, err := r.level(child, opts, shared, own)
			if err != nil {
				return nil, err
			}
			level.Children = append(level.Children, below)
			if len(below.Proportions.Rows) != len(child.CellTypes) {
				whole = true
				break
			}
			copy(complete.Rows[row:], below.Proportions.Rows)
			copy(complete.Data[row*len(complete.Cols):], below.Proportions.Data)
		}
		row += len(child.CellTypes)
	}
	if !whole {
		level.Proportions = complete
	}
	return level, nil
}

// toProportions makes the columns sum to 1. The empty ones are shared equally.
func (t *Table) toProportions() {
	for s := range t.Cols {
		sum := 0.0
		for g := range t.Rows {
			sum += t.At(g, s)
		}
		for g := range t.Rows {
			if sum == 0 {
				t.Set(g, s, 1/float64(len(t.Rows)))
			} else {
				t.Set(g, s, t.At(g, s)/sum)
			}
		}
	}
}

// evaluate compares the groups of the node with the truth inside it.
func (r *run) evaluate(node *Node, relative *Table) (*Metrics, error) {
	types, err := r.truth.Select(node.CellTypes, relative.Cols)
	if err != nil {
		return nil, err
	}
	groupOf := map[string]string{}
	for _, child := range node.Children {
		for _, t := range child.CellTypes {
			groupOf[t] = child.Name
		}
	}
	truth := NewTable(relative.Rows, relative.Cols)
	for i, t := range node.CellTypes {
		if len(node.Children) > 0 {
			t = groupOf[t]
		}
		row := truth.Row(slices.Index(relative.Rows, t))
		for s, v := range types.Row(i) {
			row[s] += v
		}
	}
	truth.toProportions()
	return Evaluate(truth, relative)
}

// markersInSeveralGroups returns the markers of the cell types of a group that
// are also markers in another group.
func (r *run) markersInSeveralGroups(node *Node, opts Options) (map[string]bool, error) {
	opts.AllMarkers, opts.DeleteSharedInternalMarkers = true, true
	opts.FilterMarkers, opts.FoldChangeFirst = nil, false
	seen, shared := map[string]bool{}, map[string]bool{}
	for _, child := range node.Children {
		if len(child.CellTypes) < 2 {
			continue
		}
		reference, err := referenceOf(r.cells, r.cells.Types, sorted(child.CellTypes),
			opts.Reference, nil, opts.Threads)
		if err != nil {
			return nil, err
		}
		markers, _, err := levelMarkers(r.cells, r.cells.Types, reference, &opts, nil, nil)
		if err != nil {
			return nil, err
		}
		for _, gene := range markers {
			if seen[gene] {
				shared[gene] = true
			}
		}
		for _, gene := range markers {
			seen[gene] = true
		}
	}
	return shared, nil
}

// Simulate adds up the cells of each sample and deconvolves the result. The
// cells of types that are not in the tree are also in the mixture, but not in the
// reference. It returns also the bulk data and the true proportions.
func Simulate(c *Cells, tree *Node, opts Options) (level *Level, bulk, truth *Table, err error) {
	if bulk, truth, err = PseudoBulk(c); err != nil {
		return nil, nil, nil, err
	}
	level, err = DeconvolveTree(bulk, c, tree, truth, opts)
	return level, bulk, truth, err
}
