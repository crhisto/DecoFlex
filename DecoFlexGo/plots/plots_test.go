package plots

import (
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
	nmmflex "github.com/crhisto/NMMFlex/NMMFlexGo"
	"gonum.org/v1/plot"
	"gonum.org/v1/plot/vg"
)

const folder = "../../reference_cases/"

// save writes the plot in DECOFLEX_PLOTS, to see it, or in a temporary folder, and
// checks that the file has the texts.
func save(t *testing.T, p *plot.Plot, err error, name string, texts ...string) {
	t.Helper()
	if err != nil {
		t.Fatal(err)
	}
	to := os.Getenv("DECOFLEX_PLOTS")
	if to == "" {
		to = t.TempDir()
	}
	for _, extension := range []string{".svg", ".png"} {
		if err := p.Save(12*vg.Centimeter, 10*vg.Centimeter, filepath.Join(to, name+extension)); err != nil {
			t.Fatal(err)
		}
	}
	file, err := os.ReadFile(filepath.Join(to, name+".svg"))
	if err != nil {
		t.Fatal(err)
	}
	for _, text := range texts {
		if !strings.Contains(string(file), ">"+text+"<") {
			t.Errorf("%s does not have the text %q", name, text)
		}
	}
}

func TestPlots(t *testing.T) {
	c, err := decoflex.ReadCells(folder+"counts.mtx", folder+"genes.txt", folder+"cells.tsv", "type", "sample")
	if err != nil {
		t.Fatal(err)
	}
	reference, err := decoflex.BuildReference(c, nil, decoflex.BasisMVW)
	if err != nil {
		t.Fatal(err)
	}
	p, err := Dendrogram(reference, 3, "", "")
	save(t, p, err, "dendrogram", append(slices.Clone(reference.Cols), "Cut in 3 groups")...)
	p, err = Correlations(reference)
	save(t, p, err, "correlations", append(slices.Clone(reference.Cols), "1.00")...)
	if _, err := Dendrogram(reference, 8, "", ""); err == nil {
		t.Error("7 cell types were cut in 8 groups")
	}

	bulk, err := decoflex.ReadTable(folder + "bulk.tsv")
	if err != nil {
		t.Fatal(err)
	}
	opts := decoflex.DefaultOptions()
	opts.LogFCThreshold = 1
	level, err := decoflex.DeconvolveTree(bulk, c, decoflex.NewNode(reference.Cols), nil, opts)
	if err != nil {
		t.Fatal(err)
	}
	p, err = Convergence(level.History)
	save(t, p, err, "convergence", "Total", "Change")
	if _, err := Convergence(nil); err == nil {
		t.Error("an empty history was drawn")
	}

	genes := slices.DeleteFunc(slices.Clone(reference.Rows), func(gene string) bool {
		return !slices.Contains(bulk.Rows, gene)
	})
	x, err := bulk.Select(genes, nil)
	if err != nil {
		t.Fatal(err)
	}
	w, err := reference.Select(genes, nil)
	if err != nil {
		t.Fatal(err)
	}
	settings := nmmflex.DefaultOptions()
	settings.FixedW, settings.MaxIterations = w.Matrix, 50
	weights := []float64{0, 0.5, 1}
	results, err := nmmflex.GridSearch(x.Matrix, x.Matrix, w.Matrix, 7, weights, weights, settings)
	if err != nil {
		t.Fatal(err)
	}
	p, err = GridSearch(results)
	save(t, p, err, "grid", "alpha", "beta", "0.5")
	p, err = Convergence(results[len(results)-1].History)
	save(t, p, err, "convergence_all", "X", "Y", "Z", "Total", "Change")
	p, err = GridSearch(results[:3])
	save(t, p, err, "grid_line", "Divergence")
}
