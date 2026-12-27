// Package plots draws the references, the trees and the deconvolutions.
//
// To save a plot use its method Save(width, height, "name.pdf"), with the sizes in
// the units of gonum.org/v1/plot/vg. The extension can also be png or svg.
package plots

import (
	"fmt"
	"image/color"
	"math"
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
// decoflex.Discover cuts. If k is not 0, a line shows where it is cut in k groups.
func Dendrogram(reference *decoflex.Table, k int, distance decoflex.Distance, method decoflex.LinkageMethod) (*plot.Plot, error) {
	merges, err := decoflex.Linkage(reference, distance, method)
	if err != nil {
		return nil, err
	}
	n := len(reference.Cols)
	if k != 0 && (k < 2 || k > n) {
		return nil, fmt.Errorf("plots: %d cell types can not be cut in %d groups", n, k)
	}
	leaves := make([][]int, n)
	for i := range leaves {
		leaves[i] = []int{i}
	}
	for _, m := range merges {
		leaves[m.A] = append(leaves[m.A], leaves[m.B]...)
	}
	x, height, names := make([]float64, n), make([]float64, n), make([]string, n)
	for at, column := range leaves[0] {
		x[column], names[at] = float64(at), reference.Cols[column]
	}
	p := newPlot("", "Distance")
	for _, m := range merges {
		if err := addLine(p, "", blue, false, plotter.XYs{{X: x[m.A], Y: height[m.A]},
			{X: x[m.A], Y: m.Height}, {X: x[m.B], Y: m.Height}, {X: x[m.B], Y: height[m.B]}}); err != nil {
			return nil, err
		}
		x[m.A], height[m.A] = (x[m.A]+x[m.B])/2, m.Height
	}
	if k != 0 {
		heights := []float64{0}
		for _, m := range merges {
			heights = append(heights, m.Height)
		}
		slices.Sort(heights)
		at := (heights[n-k] + heights[n-k+1]) / 2
		if err := addLine(p, "", orange, true, plotter.XYs{{X: -0.5, Y: at}, {X: float64(n) - 0.5, Y: at}}); err != nil {
			return nil, err
		}
		p.Title.Text = fmt.Sprintf("Cut in %d groups", k)
	}
	p.X.Min, p.X.Max, p.Y.Min = -0.5, float64(n)-0.5, 0
	nameTicks(&p.X, names)
	vertical(&p.X)
	return p, nil
}

// Correlations draws the correlations between the profiles of the cell types.
func Correlations(reference *decoflex.Table) (*plot.Plot, error) {
	correlation := decoflex.Correlations(reference)
	p, err := heatmap(correlation, "%.2f")
	if err == nil {
		vertical(&p.X)
	}
	return p, err
}

// Convergence draws the divergence of each iteration, from the History of a Level or
// of a result of NMMFlex.
func Convergence(history []nmmflex.Step) (*plot.Plot, error) {
	p := newPlot("Iteration", "Divergence")
	p.Y.Scale, p.Y.Tick.Marker = plot.LogScale{}, plot.LogTicks{Prec: 1}
	p.Legend.Top = true
	lines := []struct {
		name  string
		color color.Color
		value func(nmmflex.Step) float64
	}{
		{"X", blue, func(s nmmflex.Step) float64 { return s.X }},
		{"Y", orange, func(s nmmflex.Step) float64 { return s.Y }},
		{"Z", aqua, func(s nmmflex.Step) float64 { return s.Z }},
		{"Total", ink, func(s nmmflex.Step) float64 { return s.Total }},
		{"Change", muted, func(s nmmflex.Step) float64 { return s.Delta }},
	}
	var used []int
	points := make([]plotter.XYs, len(lines))
	for i, line := range lines {
		for iteration, step := range history {
			if v := line.value(step); v > 0 && !math.IsInf(v, 0) { // it is a logarithm
				points[i] = append(points[i], plotter.XY{X: float64(iteration), Y: v})
			}
		}
		if len(points[i]) > 0 {
			used = append(used, i)
		}
	}
	if len(used) == 0 {
		return nil, fmt.Errorf("plots: the history does not have iterations")
	}
	if used[0] == 0 && len(used) > 1 && used[1] == 3 {
		used = used[1:] // the total is only X
	}
	for _, i := range used {
		if err := addLine(p, lines[i].name, lines[i].color, i == 4, points[i]); err != nil {
			return nil, err
		}
	}
	// Space for the legend.
	p.Y.Max *= math.Pow(p.Y.Max/p.Y.Min, 0.09*float64(len(used)))
	return p, nil
}

// GridSearch draws the divergence of the results of nmmflex.GridSearch: a line if
// only one of the weights changes, and a heatmap if both do.
func GridSearch(results []nmmflex.GridResult) (*plot.Plot, error) {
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
			table.Set(slices.Index(betas, r.Beta), slices.Index(alphas, r.Alpha), r.Divergence)
		}
		p, err := heatmap(table, "%.3g")
		if err == nil {
			p.X.Label.Text, p.Y.Label.Text = "alpha", "beta"
		}
		return p, err
	}
	name, points := "alpha", make(plotter.XYs, len(results))
	for i, r := range results {
		points[i] = plotter.XY{X: r.Alpha, Y: r.Divergence}
		if len(betas) > 1 {
			name, points[i].X = "beta", r.Beta
		}
	}
	slices.SortFunc(points, func(a, b plotter.XY) int {
		if a.X < b.X {
			return -1
		}
		return 1
	})
	p := newPlot(name, "Divergence")
	// The default labels can be all the same if the values are close.
	p.Y.Tick.Marker = plot.TickerFunc(func(from, to float64) []plot.Tick {
		ticks := plot.DefaultTicks{}.Ticks(from, to)
		for i, tick := range ticks {
			if tick.Label != "" {
				ticks[i].Label = strconv.FormatFloat(tick.Value, 'g', 7, 64)
			}
		}
		return ticks
	})
	if err := addLine(p, "", blue, false, points); err != nil {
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

func addLine(p *plot.Plot, name string, c color.Color, dashed bool, points plotter.XYs) error {
	line, err := plotter.NewLine(points)
	if err != nil {
		return err
	}
	line.Color, line.Width = c, vg.Points(1.5)
	if dashed {
		line.Dashes = []vg.Length{vg.Points(5), vg.Points(4)}
	}
	p.Add(line)
	if name != "" {
		p.Legend.Add(name, line)
	}
	return nil
}
