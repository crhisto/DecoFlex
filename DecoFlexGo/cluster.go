package decoflex

import (
	"fmt"
	"math"
	"slices"
)

// Distance is a distance between cell types, with its name in dist of R.
type Distance string

const (
	Euclidean Distance = "euclidean" // the default
	Maximum   Distance = "maximum"
	Manhattan Distance = "manhattan"
	Canberra  Distance = "canberra"
)

// LinkageMethod is a way of joining the groups, with its name in hclust of R.
type LinkageMethod string

const (
	Average  LinkageMethod = "average" // the default
	Complete LinkageMethod = "complete"
	Single   LinkageMethod = "single"
	McQuitty LinkageMethod = "mcquitty"
	WardD    LinkageMethod = "ward.D"
	WardD2   LinkageMethod = "ward.D2"
	Centroid LinkageMethod = "centroid"
	Median   LinkageMethod = "median"
)

// Merge joins the groups of the columns A and B, the first ones of each group, at a
// distance. A is before B, and is the first column of the new group.
type Merge struct {
	A, B   int
	Height float64
}

// Linkage is the hierarchical clustering of the columns of a reference, by the
// distances between their correlations with all of them. It gives the merges in
// order. Discover uses it with the empty strings, that are the defaults.
func Linkage(reference *Table, distance Distance, method LinkageMethod) ([]Merge, error) {
	n := len(reference.Cols)
	correlation := Correlations(reference)
	d := make([][]float64, n)
	for a := range d {
		d[a] = make([]float64, n)
		for b := range d[a] {
			var err error
			if d[a][b], err = distance.between(correlation.Row(a), correlation.Row(b)); err != nil {
				return nil, err
			}
			if method == WardD2 {
				d[a][b] *= d[a][b]
			}
		}
	}
	size, used := make([]float64, n), make([]bool, n)
	for i := range size {
		size[i], used[i] = 1, true
	}
	var merges []Merge
	for range n - 1 {
		x, y, smallest := -1, -1, math.Inf(1)
		for a := range n {
			for b := a + 1; b < n && used[a]; b++ {
				if used[b] && d[a][b] < smallest {
					x, y, smallest = a, b, d[a][b]
				}
			}
		}
		if x < 0 {
			return nil, fmt.Errorf("decoflex: the correlations between the cell types %q can not be calculated", reference.Cols)
		}
		for i := range n {
			if used[i] && i != x && i != y {
				value, err := method.join(d[x][i], d[y][i], smallest, size[x], size[y], size[i])
				if err != nil {
					return nil, err
				}
				d[x][i], d[i][x] = value, value
			}
		}
		if method == WardD2 {
			smallest = math.Sqrt(smallest)
		}
		merges = append(merges, Merge{x, y, smallest})
		size[x] += size[y]
		used[y] = false
	}
	return merges, nil
}

// Correlations returns the correlations between the columns.
func Correlations(t *Table) *Table {
	out := NewTable(t.Cols, t.Cols)
	for a := range t.Cols {
		for b := range t.Cols {
			out.Set(a, b, pearson(t.column(a), t.column(b)))
		}
	}
	return out
}

func (d Distance) between(a, b []float64) (float64, error) {
	sum := 0.0
	for i := range a {
		difference := math.Abs(a[i] - b[i])
		switch d {
		case "", Euclidean:
			sum += difference * difference
		case Maximum:
			sum = max(sum, difference)
		case Manhattan:
			sum += difference
		case Canberra:
			if total := math.Abs(a[i]) + math.Abs(b[i]); total > 0 {
				sum += difference / total
			}
		default:
			return 0, fmt.Errorf("decoflex: the distance %q does not exist", d)
		}
	}
	if d == "" || d == Euclidean {
		return math.Sqrt(sum), nil
	}
	return sum, nil
}

// join is the formula of Lance and Williams: the distance between a third group and
// the union of x and y, from the ones between the three.
func (m LinkageMethod) join(x, y, xy, sizeX, sizeY, size float64) (float64, error) {
	both := sizeX + sizeY
	switch m {
	case "", Average:
		return (x*sizeX + y*sizeY) / both, nil
	case Complete:
		return max(x, y), nil
	case Single:
		return min(x, y), nil
	case McQuitty:
		return (x + y) / 2, nil
	case WardD, WardD2:
		return ((sizeX+size)*x + (sizeY+size)*y - size*xy) / (both + size), nil
	case Centroid:
		return (sizeX*x + sizeY*y - sizeX*sizeY*xy/both) / both, nil
	case Median:
		return (x+y)/2 - xy/4, nil
	}
	return 0, fmt.Errorf("decoflex: the linkage method %q does not exist", m)
}

// cut returns the k groups that are left before the last merges, in the order of
// their first columns.
func cut(columns []string, merges []Merge, k int) [][]string {
	groups := make([][]int, len(columns))
	for i := range groups {
		groups[i] = []int{i}
	}
	for _, m := range merges[:len(columns)-k] {
		groups[m.A] = append(groups[m.A], groups[m.B]...)
		groups[m.B] = nil
	}
	var out [][]string
	for _, group := range groups {
		if len(group) == 0 {
			continue
		}
		slices.Sort(group)
		names := make([]string, len(group))
		for i, column := range group {
			names[i] = columns[column]
		}
		out = append(out, names)
	}
	return out
}
