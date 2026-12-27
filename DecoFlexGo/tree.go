package decoflex

import (
	"fmt"
	"math"
	"regexp"
	"slices"
	"strings"
)

// Node is a group of cell types. Without children, its cell types are separated
// in one step.
type Node struct {
	Name      string
	CellTypes []string
	Children  []*Node
	// Whole groups are not separated.
	Whole bool
	// Adjust changes the marker options of this node and the ones below.
	Adjust func(*Options)
	// JointCorrelation between the children, if the tree was discovered.
	JointCorrelation float64
}

// NewNode returns a node named after its cell types.
func NewNode(cellTypes []string, children ...*Node) *Node {
	return &Node{Name: strings.Join(cellTypes, "+"), CellTypes: cellTypes, Children: children}
}

// String writes the tree as nested parentheses.
func (n *Node) String() string {
	if len(n.CellTypes) == 1 {
		return n.CellTypes[0]
	}
	parts := n.CellTypes
	if len(n.Children) > 0 {
		parts = nil
		for _, child := range n.Children {
			parts = append(parts, child.String())
		}
	}
	return "(" + strings.Join(parts, ",") + ")"
}

var treeTokens = regexp.MustCompile(`[(),]|[^(),]+`)

// ParseTree reads a tree written as nested parentheses, like
// "((A1,A2),(B1,B2,B3),C)".
func ParseTree(text string) (*Node, error) {
	var tokens []string
	for _, token := range treeTokens.FindAllString(strings.TrimRight(strings.TrimSpace(text), ";"), -1) {
		if token = strings.TrimSpace(token); token != "" {
			tokens = append(tokens, token)
		}
	}
	next := func() string {
		if len(tokens) == 0 {
			return ""
		}
		token := tokens[0]
		tokens = tokens[1:]
		return token
	}
	bad := fmt.Errorf("decoflex: the tree is not well written: %s", text)
	var parse func() (*Node, error)
	parse = func() (*Node, error) {
		token := next()
		if token == "" || token == ")" || token == "," {
			return nil, bad
		}
		if token != "(" {
			return NewNode([]string{token}), nil
		}
		var types []string
		var children []*Node
		leaf := true
		for {
			child, err := parse()
			if err != nil {
				return nil, err
			}
			children = append(children, child)
			types = append(types, child.CellTypes...)
			leaf = leaf && len(child.CellTypes) == 1
			switch next() {
			case ",":
			case ")":
				if leaf {
					children = nil
				}
				return NewNode(types, children...), nil
			default:
				return nil, bad
			}
		}
	}
	root, err := parse()
	if err == nil && len(tokens) > 0 {
		err = bad
	}
	if err != nil {
		return nil, err
	}
	return root, nil
}

func (n *Node) check(known []string) error {
	if len(appearance(n.CellTypes)) != len(n.CellTypes) {
		return fmt.Errorf("decoflex: there are repeated cell types in %v", n)
	}
	if missing := without(n.CellTypes, known); len(missing) > 0 {
		return fmt.Errorf("decoflex: these cell types of the tree are not in the data: %q", missing)
	}
	if len(n.Children) == 0 {
		return nil
	}
	var below []string
	for _, child := range n.Children {
		below = append(below, child.CellTypes...)
	}
	if len(n.Children) < 2 || !slices.Equal(sorted(below),
		sorted(n.CellTypes)) {
		return fmt.Errorf("decoflex: the children of %v must be two or more groups with all its cell types", n)
	}
	for _, child := range n.Children {
		if err := child.check(known); err != nil {
			return err
		}
	}
	return nil
}

// DiscoverOptions controls Discover. Start from DefaultDiscoverOptions.
type DiscoverOptions struct {
	Options          // of the markers that filter the genes
	MinSizeLeaf int  // groups with this number of cell types or more are divided
	MaxK        int  // maximal number of groups of a level
	MaxSingles  int  // maximal number of groups of a level with one cell type
	AllGenes    bool // do not filter the genes with the markers
}

// DefaultDiscoverOptions returns the defaults of the R package.
func DefaultDiscoverOptions() DiscoverOptions {
	return DiscoverOptions{Options: DefaultOptions(), MinSizeLeaf: 3, MaxK: 3, MaxSingles: 1}
}

// Discover finds the tree by hierarchical clustering of the reference profiles.
// At each level it tries from 2 to MaxK groups and keeps the number with the
// lowest correlation between their profiles. Without cellTypes (nil), it uses
// all of them.
func Discover(c *Cells, cellTypes []string, opts DiscoverOptions) (*Node, error) {
	if err := c.check(); err != nil {
		return nil, err
	}
	if cellTypes == nil {
		cellTypes = appearance(c.Types)
	}
	reference, err := referenceOf(c, c.Types, cellTypes, BasisMVW, opts.Threads)
	if err != nil {
		return nil, err
	}
	if !opts.AllGenes {
		markers, _, err := levelMarkers(c, c.Types, reference, &opts.Options, nil, nil)
		if err != nil {
			return nil, err
		}
		if reference, err = reference.Select(markers, nil); err != nil {
			return nil, err
		}
		c = c.withGenes(markers)
	}
	return divide(c, reference, &opts)
}

func divide(c *Cells, reference *Table, opts *DiscoverOptions) (*Node, error) {
	node := NewNode(reference.Cols)
	node.JointCorrelation = 1
	var best [][]string
	for k := 2; k <= min(opts.MaxK, len(reference.Cols)-1); k++ {
		groups := cluster(reference, k)
		singles, groupOf := 0, map[string]string{}
		for i, group := range groups {
			if len(group) == 1 {
				singles++
			}
			for _, t := range group {
				groupOf[t] = fmt.Sprint(i)
			}
		}
		if singles > opts.MaxSingles {
			continue
		}
		labels := relabel(c.Types, groupOf)
		profiles, err := referenceOf(c, labels, appearance(labels), BasisMVW, opts.Threads)
		if err != nil {
			return nil, err
		}
		if value := jointCorrelation(profiles); value < node.JointCorrelation {
			node.JointCorrelation, best = value, groups
		}
	}
	if best == nil {
		return nil, fmt.Errorf("decoflex: the cell types %q can not be divided with these options. Try another value of MaxSingles", reference.Cols)
	}
	for _, group := range best {
		child := NewNode(group)
		if len(group) >= opts.MinSizeLeaf {
			profiles, err := referenceOf(c, c.Types, group, BasisMVW, opts.Threads)
			if err != nil {
				return nil, err
			}
			if child, err = divide(c, profiles, opts); err != nil {
				return nil, err
			}
		}
		node.Children = append(node.Children, child)
	}
	return node, nil
}

// relabel returns the group of each type, or nothing.
func relabel(types []string, groupOf map[string]string) []string {
	out := make([]string, len(types))
	for i, t := range types {
		out[i] = groupOf[t]
	}
	return out
}

// cluster joins the columns in k groups, by average linkage of the distances
// between their correlations with all of them.
func cluster(reference *Table, k int) [][]string {
	n := len(reference.Cols)
	correlation := make([][]float64, n)
	for a := range correlation {
		correlation[a] = make([]float64, n)
		for b := range correlation[a] {
			correlation[a][b] = pearson(reference.column(a), reference.column(b))
		}
	}
	groups := make([][]int, n)
	distance := make([][]float64, n)
	for a := range distance {
		groups[a] = []int{a}
		distance[a] = make([]float64, n)
		for b := range distance[a] {
			sum := 0.0
			for i := range n {
				difference := correlation[a][i] - correlation[b][i]
				sum += difference * difference
			}
			distance[a][b] = math.Sqrt(sum)
		}
	}
	for ; n > k; n-- {
		x, y := 0, 1
		for a := range n {
			for b := a + 1; b < n; b++ {
				if distance[a][b] < distance[x][y] {
					x, y = a, b
				}
			}
		}
		sizeX, sizeY := float64(len(groups[x])), float64(len(groups[y]))
		for i := range n {
			mean := (distance[x][i]*sizeX + distance[y][i]*sizeY) / (sizeX + sizeY)
			distance[x][i], distance[i][x] = mean, mean
		}
		groups[x] = append(groups[x], groups[y]...)
		slices.Sort(groups[x])
		groups, distance = slices.Delete(groups, y, y+1), slices.Delete(distance, y, y+1)
		for i := range distance {
			distance[i] = slices.Delete(distance[i], y, y+1)
		}
	}
	slices.SortFunc(groups, slices.Compare)
	out := make([][]string, k)
	for i, group := range groups {
		for _, column := range group {
			out[i] = append(out[i], reference.Cols[column])
		}
	}
	return out
}
