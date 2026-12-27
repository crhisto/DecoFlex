package decoflex

import "math"

// Accuracy compares the estimated proportions with the true ones.
type Accuracy struct {
	RMSD    float64 // root mean square error
	MAD     float64 // mean absolute error
	Pearson float64
}

// Metrics has the accuracy of all the values, of each cell type and of each
// sample, in the order of the estimated table.
type Metrics struct {
	Accuracy
	RSS                float64 // residual sum of squares
	CellTypes, Samples []Accuracy
}

// Evaluate compares two tables of cell types x samples. The truth can have more
// rows and columns, and another order.
func Evaluate(truth, estimated *Table) (*Metrics, error) {
	truth, err := truth.Select(estimated.Rows, estimated.Cols)
	if err != nil {
		return nil, err
	}
	m := &Metrics{Accuracy: accuracy(truth.Data, estimated.Data)}
	m.RSS = m.RMSD * m.RMSD * float64(len(truth.Data))
	for i := range estimated.Rows {
		m.CellTypes = append(m.CellTypes, accuracy(truth.Row(i), estimated.Row(i)))
	}
	for j := range estimated.Cols {
		m.Samples = append(m.Samples, accuracy(truth.column(j), estimated.column(j)))
	}
	return m, nil
}

// Change is the comparison of a cell type between two conditions.
type Change struct {
	CellType     string
	Mean1, Mean2 float64
	PValue       float64
}

// CompareConditions does the t-test of Welch of each cell type between two lists of
// samples, to find the types that change between two conditions.
func CompareConditions(proportions *Table, first, second []string) ([]Change, error) {
	one, err := proportions.Select(nil, first)
	if err != nil {
		return nil, err
	}
	two, err := proportions.Select(nil, second)
	if err != nil {
		return nil, err
	}
	out := make([]Change, len(proportions.Rows))
	for i, t := range proportions.Rows {
		n1, mean1, variance1 := moments(one.Row(i), ones(len(first)))
		n2, mean2, variance2 := moments(two.Row(i), ones(len(second)))
		out[i] = Change{t, mean1, mean2, welch(n1, mean1, variance1, n2, mean2, variance2)}
	}
	return out, nil
}

func ones(n int) []float64 {
	out := make([]float64, n)
	for i := range out {
		out[i] = 1
	}
	return out
}

func accuracy(truth, estimated []float64) Accuracy {
	squares, absolute := 0.0, 0.0
	for i, t := range truth {
		squares += (t - estimated[i]) * (t - estimated[i])
		absolute += math.Abs(t - estimated[i])
	}
	n := float64(len(truth))
	return Accuracy{math.Sqrt(squares / n), absolute / n, pearson(truth, estimated)}
}

func pearson(a, b []float64) float64 {
	meanA, meanB, n := 0.0, 0.0, float64(len(a))
	for i := range a {
		meanA += a[i] / n
		meanB += b[i] / n
	}
	aa, bb, ab := 0.0, 0.0, 0.0
	for i := range a {
		x, y := a[i]-meanA, b[i]-meanB
		aa, bb, ab = aa+x*x, bb+y*y, ab+x*y
	}
	return ab / math.Sqrt(aa*bb)
}
