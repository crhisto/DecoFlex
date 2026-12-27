// Package plots draws the references, the trees and the deconvolutions.
//
// To save a plot use its method Save(width, height, "name.pdf"), with the sizes in
// the units of gonum.org/v1/plot/vg. The extension can also be png or svg.
package plots

import (
	"cmp"
	"errors"
	"fmt"
	"image/color"
	"math"
	"path/filepath"
	"slices"
	"strconv"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
	nmmflex "github.com/crhisto/NMMFlex/NMMFlexGo"
	"gonum.org/v1/plot"
	"gonum.org/v1/plot/plotter"
	"gonum.org/v1/plot/text"
	"gonum.org/v1/plot/vg"
	"gonum.org/v1/plot/vg/draw"
)

var (
	ink    = color.RGBA{0x19, 0x19, 0x19, 255}
	muted  = color.RGBA{0x66, 0x66, 0x66, 255}
	blue   = color.RGBA{0x25, 0x7d, 0xe0, 255}
	orange = color.RGBA{0xf4, 0x72, 0x30, 255}
	aqua   = color.RGBA{0x00, 0xb8, 0x94, 255}
	light  = color.RGBA{0xf4, 0xf8, 0xfd, 255}
	dark   = color.RGBA{0x0d, 0x3a, 0x70, 255}
)

// Dendrogram draws the clustering of the cell types of a reference, the one that
// decoflex.Discover cuts. If k is not 0, a line shows where it is cut in k groups, and
// each group is in a box.
func Dendrogram(reference *decoflex.Table, k int, distance decoflex.Distance, method decoflex.LinkageMethod) (*plot.Plot, error) {
	merges, err := decoflex.Linkage(reference, distance, method)
	if err != nil {
		return nil, err
	}
	return dendrogram(reference.Cols, merges, k)
}

func dendrogram(columns []string, merges []decoflex.Merge, k int) (*plot.Plot, error) {
	n := len(columns)
	if k != 0 && (k < 2 || k > n) {
		return nil, fmt.Errorf("plots: %d cell types can not be cut in %d groups", n, k)
	}
	order, lines, sizes := branches(merges, k)
	names := make([]string, n)
	for at, column := range order {
		names[at] = columns[column]
	}
	p := newPlot("", "Distance")
	for _, line := range lines {
		if err := addLine(p, blue, false, line); err != nil {
			return nil, err
		}
	}
	if k != 0 {
		heights := []float64{0}
		for _, m := range merges {
			heights = append(heights, m.Height)
		}
		slices.Sort(heights)
		at := (heights[n-k] + heights[n-k+1]) / 2
		if err := addLine(p, orange, true, plotter.XYs{{X: -0.5, Y: at}, {X: float64(n) - 0.5, Y: at}}); err != nil {
			return nil, err
		}
		first := 0
		for _, size := range sizes {
			left, right := float64(first)-0.4, float64(first+size)-0.6
			box, err := plotter.NewLine(plotter.XYs{{X: left, Y: 0}, {X: left, Y: at}, {X: right, Y: at}, {X: right, Y: 0}, {X: left, Y: 0}})
			if err != nil {
				return nil, err
			}
			box.Color = orange
			p.Add(box)
			first += size
		}
		p.Title.Text = fmt.Sprintf("Cut in %d groups", k)
	}
	p.X.Min, p.X.Max, p.Y.Min = -0.5, float64(n)-0.5, 0
	nameTicks(&p.X, names)
	vertical(&p.X)
	return p, nil
}

// branches returns the order of the columns in the tree of the merges, the lines of
// each merge, with the columns in 0, 1, 2..., and the sizes of the k groups in order.
func branches(merges []decoflex.Merge, k int) (order []int, lines []plotter.XYs, sizes []int) {
	n := len(merges) + 1
	leaves, x, height := make([][]int, n), make([]float64, n), make([]float64, n)
	for i := range leaves {
		leaves[i] = []int{i}
	}
	size := make([]int, n) // of the groups, by their first column
	for i, m := range merges {
		if i == n-k {
			for first, group := range leaves {
				size[first] = len(group)
			}
		}
		leaves[m.A], leaves[m.B] = append(leaves[m.A], leaves[m.B]...), nil
	}
	order = leaves[0]
	for at, column := range order {
		x[column] = float64(at)
		if size[column] > 0 {
			sizes = append(sizes, size[column])
		}
	}
	for _, m := range merges {
		lines = append(lines, plotter.XYs{{X: x[m.A], Y: height[m.A]}, {X: x[m.A], Y: m.Height},
			{X: x[m.B], Y: m.Height}, {X: x[m.B], Y: height[m.B]}})
		x[m.A], height[m.A] = (x[m.A]+x[m.B])/2, m.Height
	}
	return order, lines, sizes
}

// Correlations draws the correlations between the profiles of the cell types. The
// similar ones are together, in the order of the trees at the sides. As in R, these
// join the groups by the largest distance (decoflex.Complete).
func Correlations(reference *decoflex.Table) (*plot.Plot, error) {
	merges, err := decoflex.Linkage(reference, decoflex.Euclidean, decoflex.Complete)
	if err != nil {
		return nil, err
	}
	order, lines, _ := branches(merges, 0)
	names := make([]string, len(order))
	for at, column := range order {
		names[at] = reference.Cols[column]
	}
	sorted, err := decoflex.Correlations(reference).Select(names, names)
	if err != nil {
		return nil, err
	}
	p, err := heatmap(sorted, "%.2f")
	if err != nil {
		return nil, err
	}
	n := float64(len(names))
	scale := 0.15 * n
	if len(merges) > 0 && merges[len(merges)-1].Height > 0 {
		scale /= merges[len(merges)-1].Height
	}
	for _, line := range lines {
		top, right := make(plotter.XYs, len(line)), make(plotter.XYs, len(line))
		for i, point := range line {
			height := n - 0.4 + scale*point.Y
			top[i], right[i] = plotter.XY{X: point.X, Y: height}, plotter.XY{X: height, Y: n - 1 - point.X}
		}
		for _, points := range []plotter.XYs{top, right} {
			branch, err := plotter.NewLine(points)
			if err != nil {
				return nil, err
			}
			branch.Color = muted
			p.Add(branch)
		}
	}
	vertical(&p.X)
	return p, nil
}

// ConvergenceOptions changes what Convergence draws. The empty one draws everything.
type ConvergenceOptions struct {
	// Lines to draw, from "X", "Y", "Z", "Total" and "Change".
	Lines []string
	// With Scale, Y and Z are multiplied by Alpha and Beta. With the weights of the
	// model, they are their parts of the total.
	Scale       bool
	Alpha, Beta float64
	// Zoom adds a plot below with only the iterations between these two. It needs twice
	// the height.
	Zoom [2]int
}

// Convergence draws the divergence of each iteration, from the History of a Level or
// of a result of NMMFlex.
func Convergence(history []nmmflex.Step, opts ConvergenceOptions) (*plot.Plot, error) {
	alpha, beta := 1.0, 1.0
	if opts.Scale {
		alpha, beta = opts.Alpha, opts.Beta
	}
	lines := []line{
		{"X", blue, func(s nmmflex.Step) float64 { return s.X }, nil},
		{"Y", orange, func(s nmmflex.Step) float64 { return s.Y * alpha }, nil},
		{"Z", aqua, func(s nmmflex.Step) float64 { return s.Z * beta }, nil},
		{"Total", ink, func(s nmmflex.Step) float64 { return s.Total }, nil},
		{"Change", muted, func(s nmmflex.Step) float64 { return s.Delta }, nil},
	}
	for _, name := range opts.Lines {
		if !slices.ContainsFunc(lines, func(l line) bool { return l.name == name }) {
			return nil, fmt.Errorf("plots: the line %q does not exist", name)
		}
	}
	var used []line
	for _, l := range lines {
		for iteration, step := range history {
			if v := l.value(step); v > 0 && !math.IsInf(v, 0) { // it is a logarithm
				l.points = append(l.points, plotter.XY{X: float64(iteration), Y: v})
			}
		}
		if len(l.points) > 0 && (len(opts.Lines) == 0 || slices.Contains(opts.Lines, l.name)) {
			used = append(used, l)
		}
	}
	if len(opts.Lines) == 0 && len(used) > 1 && used[0].name == "X" && used[1].name == "Total" {
		used = used[1:] // the total is only X
	}
	p, err := convergence(used)
	if err != nil {
		return nil, err
	}
	for _, l := range used {
		p.Legend.Add(l.name, l)
	}
	// Space for the legend.
	p.Legend.Top = true
	p.Y.Max *= math.Pow(p.Y.Max/p.Y.Min, 0.09*float64(len(used)))
	if opts.Zoom == [2]int{} {
		return p, nil
	}
	from, to := float64(opts.Zoom[0]), float64(opts.Zoom[1])
	for i, l := range used {
		used[i].points = slices.DeleteFunc(slices.Clone(l.points), func(point plotter.XY) bool {
			return point.X < from || point.X > to
		})
	}
	below, err := convergence(used)
	if err != nil {
		return nil, fmt.Errorf("%w between %v and %v", err, from, to)
	}
	area, err := plotter.NewPolygon(plotter.XYs{{X: from, Y: p.Y.Min}, {X: to, Y: p.Y.Min}, {X: to, Y: p.Y.Max}, {X: from, Y: p.Y.Max}})
	if err != nil {
		return nil, err
	}
	area.Color, area.LineStyle.Width = color.NRGBA{0x66, 0x66, 0x66, 0x26}, 0
	p.Add(area)
	return together(panels{{p}, {below}}), nil
}

// line is one of the lines of Convergence.
type line struct {
	name   string
	color  color.Color
	value  func(nmmflex.Step) float64
	points plotter.XYs
}

func (l line) dashed() bool { return l.name == "Change" }

// Thumbnail draws the line in the legend.
func (l line) Thumbnail(c *draw.Canvas) {
	(&plotter.Line{LineStyle: lineStyle(l.color, l.dashed())}).Thumbnail(c)
}

func convergence(lines []line) (*plot.Plot, error) {
	p := newPlot("Iteration", "Divergence")
	p.Y.Scale, p.Y.Tick.Marker = plot.LogScale{}, plot.LogTicks{Prec: 1}
	empty := true
	for _, l := range lines {
		if len(l.points) == 0 {
			continue
		}
		empty = false
		if err := addLine(p, l.color, l.dashed(), l.points); err != nil {
			return nil, err
		}
	}
	if empty {
		return nil, fmt.Errorf("plots: the history does not have iterations")
	}
	return p, nil
}

// SaveConvergence writes a PDF with Convergence for each result of nmmflex.GridSearch.
// With Scale, the weights are the ones of each result.
func SaveConvergence(results []nmmflex.GridResult, folder string, opts ConvergenceOptions) error {
	height := 12 * vg.Centimeter
	if opts.Zoom != [2]int{} {
		height *= 2
	}
	for _, r := range results {
		opts.Alpha, opts.Beta = r.Alpha, r.Beta
		p, err := Convergence(r.History, opts)
		if err != nil {
			return err
		}
		p.Title.Text = fmt.Sprintf("alpha = %v, beta = %v", r.Alpha, r.Beta)
		name := fmt.Sprintf("convergence_alpha_%v_beta_%v.pdf", r.Alpha, r.Beta)
		if err := p.Save(16*vg.Centimeter, height, filepath.Join(folder, name)); err != nil {
			return err
		}
	}
	return nil
}

// Value is a result of the models of a grid search.
type Value string

const (
	Divergence Value = "Divergence"
	Change     Value = "Change" // of the divergence in the last iteration
)

func (v Value) of(r nmmflex.GridResult) float64 {
	if v == Change {
		return r.Delta
	}
	return r.Divergence
}

// GridSearch draws the results of nmmflex.GridSearch. If only one of the weights
// changes, a line with the divergence and other below with its last change, or only the
// value if it is not empty. If both change, a heatmap of the value, that is the
// divergence by default.
func GridSearch(results []nmmflex.GridResult, value Value) (*plot.Plot, error) {
	if value != "" && value != Divergence && value != Change {
		return nil, fmt.Errorf("plots: the value %q does not exist", value)
	}
	var alphas, betas []float64
	for _, r := range results {
		alphas, betas = append(alphas, r.Alpha), append(betas, r.Beta)
	}
	slices.Sort(alphas)
	slices.Sort(betas)
	alphas, betas = slices.Compact(alphas), slices.Compact(betas)
	if len(alphas) > 1 && len(betas) > 1 {
		table := decoflex.NewTable(names(betas), names(alphas))
		for i := range table.Data {
			table.Data[i] = math.NaN()
		}
		for _, r := range results {
			table.Set(slices.Index(betas, r.Beta), slices.Index(alphas, r.Alpha), value.of(r))
		}
		p, err := heatmap(table, "%.3g")
		if err == nil {
			p.X.Label.Text, p.Y.Label.Text = "alpha", "beta"
			p.Title.Text = string(cmp.Or(value, Divergence))
		}
		return p, err
	}
	if value != "" {
		return gridLine(results, value, len(betas) > 1)
	}
	divergence, err := gridLine(results, Divergence, len(betas) > 1)
	if err != nil {
		return nil, err
	}
	change, err := gridLine(results, Change, len(betas) > 1)
	if err != nil {
		return nil, err
	}
	return together(panels{{divergence}, {change}}), nil
}

func gridLine(results []nmmflex.GridResult, value Value, byBeta bool) (*plot.Plot, error) {
	name, points := "alpha", make(plotter.XYs, len(results))
	for i, r := range results {
		points[i] = plotter.XY{X: r.Alpha, Y: value.of(r)}
		if byBeta {
			name, points[i].X = "beta", r.Beta
		}
	}
	slices.SortFunc(points, func(a, b plotter.XY) int { return cmp.Compare(a.X, b.X) })
	p := newPlot(name, string(value))
	// The default labels can be all the same if the values are close.
	p.Y.Tick.Marker = plot.TickerFunc(func(from, to float64) []plot.Tick {
		ticks := plot.DefaultTicks{}.Ticks(from, to)
		digits := 3 + int(math.Log10(math.Abs(to)/(to-from)+1))
		for i, tick := range ticks {
			if tick.Label != "" {
				ticks[i].Label = strconv.FormatFloat(tick.Value, 'g', digits, 64)
			}
		}
		return ticks
	})
	if err := addLine(p, blue, false, points); err != nil {
		return nil, err
	}
	scatter, err := plotter.NewScatter(points)
	if err != nil {
		return nil, err
	}
	scatter.Color, scatter.Radius, scatter.Shape = blue, vg.Points(4), draw.CircleGlyph{}
	p.Add(scatter)
	return p, nil
}

// Discovery draws how decoflex.Discover found a tree. There is a plot for each group
// that it divided, with the clustering of its cell types, their correlations, and the
// ones of the new groups. They need three times the width of the others.
func Discovery(tree *decoflex.Node) ([]*plot.Plot, error) {
	var out []*plot.Plot
	for nodes := []*decoflex.Node{tree}; len(nodes) > 0; nodes = nodes[1:] {
		node := nodes[0]
		nodes = append(nodes, node.Children...)
		if node.Clustering == nil {
			continue
		}
		clustering, err := dendrogram(node.CellTypes, node.Clustering.Merges, len(node.Children))
		if err != nil {
			return nil, err
		}
		types, err := Correlations(node.Clustering.Reference)
		if err != nil {
			return nil, err
		}
		short := make([]string, len(node.Children))
		for i, child := range node.Children {
			short[i] = child.Name
			if more := len(child.CellTypes) - 1; more > 2 {
				short[i] = fmt.Sprintf("%s and %d more", child.CellTypes[0], more)
			}
		}
		profiles := *node.Clustering.Groups
		profiles.Cols = short
		groups, err := Correlations(&profiles)
		if err != nil {
			return nil, err
		}
		types.Title.Text, groups.Title.Text = "Cell types", "Groups"
		out = append(out, together(panels{{clustering, types, groups}}))
	}
	if len(out) == 0 {
		return nil, errors.New("plots: this tree was not made by decoflex.Discover")
	}
	return out, nil
}

// panels are several plots in one, by rows.
type panels [][]*plot.Plot

// Plot draws them in the place of the data of the other plot.
func (ps panels) Plot(c draw.Canvas, _ *plot.Plot) {
	space := vg.Points(12)
	tiles := draw.Tiles{Rows: len(ps), Cols: len(ps[0]), PadX: space, PadY: space}
	for i, row := range plot.Align(ps, tiles, c) {
		for j, place := range row {
			ps[i][j].Draw(place)
		}
	}
}

func together(ps panels) *plot.Plot {
	p := newPlot("", "")
	p.HideAxes()
	p.Add(ps)
	return p
}

// grid is a table with the first row on the top.
type grid struct{ *decoflex.Table }

func (g grid) Dims() (columns, rows int) { return len(g.Cols), len(g.Rows) }
func (g grid) Z(column, row int) float64 { return g.At(len(g.Rows)-1-row, column) }
func (g grid) X(column int) float64      { return float64(column) }
func (g grid) Y(row int) float64         { return float64(row) }

type shades []color.Color

func (s shades) Colors() []color.Color { return s }

// blues goes from light to dark, with the same hue as the lines.
func blues() shades {
	out := make(shades, 101)
	for i := range out {
		from, to, at := light, blue, float64(i)/50
		if i > 50 {
			from, to, at = blue, dark, at-1
		}
		mix := func(a, b uint8) uint8 { return uint8(math.Round(float64(a) + at*(float64(b)-float64(a)))) }
		out[i] = color.RGBA{mix(from.R, to.R), mix(from.G, to.G), mix(from.B, to.B), 255}
	}
	return out
}

func heatmap(t *decoflex.Table, format string) (*plot.Plot, error) {
	cells := plotter.NewHeatMap(grid{t}, blues())
	if !(cells.Max > cells.Min) {
		cells.Min-- // all the values are the same
	}
	p := newPlot("", "")
	p.Add(cells)
	labels := plotter.XYLabels{}
	for i := range t.Rows {
		for j, v := range t.Row(i) {
			if !math.IsNaN(v) {
				labels.XYs = append(labels.XYs, plotter.XY{X: float64(j), Y: float64(len(t.Rows) - 1 - i)})
				labels.Labels = append(labels.Labels, fmt.Sprintf(format, v))
			}
		}
	}
	values, err := plotter.NewLabels(labels)
	if err != nil {
		return nil, err
	}
	at := 0
	for i := range t.Rows {
		for _, v := range t.Row(i) {
			if math.IsNaN(v) {
				continue
			}
			style := &values.TextStyle[at]
			style.XAlign, style.YAlign, style.Color = text.XCenter, text.YCenter, ink
			if (v-cells.Min)/(cells.Max-cells.Min) > 0.45 {
				style.Color = color.White
			}
			at++
		}
	}
	p.Add(values)
	nameTicks(&p.X, t.Cols)
	rows := slices.Clone(t.Rows)
	slices.Reverse(rows)
	nameTicks(&p.Y, rows)
	return p, nil
}

func names(values []float64) []string {
	out := make([]string, len(values))
	for i, v := range values {
		out[i] = fmt.Sprint(v)
	}
	return out
}

func newPlot(x, y string) *plot.Plot {
	p := plot.New()
	p.X.Label.Text, p.Y.Label.Text = x, y
	for _, axis := range []*plot.Axis{&p.X, &p.Y} {
		axis.LineStyle.Color, axis.Tick.LineStyle.Color = muted, muted
		axis.Tick.Label.Color, axis.Label.TextStyle.Color = muted, ink
	}
	p.Title.TextStyle.Color = ink
	return p
}

func nameTicks(axis *plot.Axis, names []string) {
	ticks := make(plot.ConstantTicks, len(names))
	for i, name := range names {
		ticks[i] = plot.Tick{Value: float64(i), Label: name}
	}
	axis.Tick.Marker, axis.Tick.LineStyle.Width, axis.LineStyle.Width = ticks, 0, 0
}

func vertical(axis *plot.Axis) {
	axis.Tick.Label.Rotation = math.Pi / 2
	axis.Tick.Label.XAlign, axis.Tick.Label.YAlign = text.XRight, text.YCenter
}

func addLine(p *plot.Plot, c color.Color, dashed bool, points plotter.XYs) error {
	line, err := plotter.NewLine(points)
	if err != nil {
		return err
	}
	line.LineStyle = lineStyle(c, dashed)
	p.Add(line)
	return nil
}

func lineStyle(c color.Color, dashed bool) draw.LineStyle {
	style := draw.LineStyle{Color: c, Width: vg.Points(1.5)}
	if dashed {
		style.Dashes = []vg.Length{vg.Points(5), vg.Points(4)}
	}
	return style
}
