package plots

import (
	"fmt"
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
	saveSize(t, p, 12, 10, name, texts...)
}

func saveSize(t *testing.T, p *plot.Plot, width, height vg.Length, name string, texts ...string) {
	t.Helper()
	to := os.Getenv("DECOFLEX_PLOTS")
	if to == "" {
		to = t.TempDir()
	}
	for _, extension := range []string{".svg", ".png"} {
		if err := p.Save(width*vg.Centimeter, height*vg.Centimeter, filepath.Join(to, name+extension)); err != nil {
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
	p, err = Convergence(level.History, ConvergenceOptions{})
	save(t, p, err, "convergence", "Total", "Change")
	if _, err := Convergence(nil, ConvergenceOptions{}); err == nil {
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
	p, err = GridSearch(results, "")
	save(t, p, err, "grid", "alpha", "beta", "0.5", "Divergence")
	p, err = GridSearch(results, Change)
	save(t, p, err, "grid_change", "Change", fmt.Sprintf("%.3g", results[1].Delta))
	p, err = GridSearch(results[:3], "")
	save(t, p, err, "grid_line", "Divergence", "Change", "772481.4", "772481.38")
	p, err = GridSearch(results[:3], Change)
	save(t, p, err, "grid_line_change", "beta", "Change")
	if _, err := GridSearch(results, "delta"); err == nil {
		t.Error("a value that does not exist was drawn")
	}

	last := results[len(results)-1]
	p, err = Convergence(last.History, ConvergenceOptions{})
	save(t, p, err, "convergence_all", "X", "Y", "Z", "Total", "Change")
	p, err = Convergence(last.History, ConvergenceOptions{Zoom: [2]int{10, 20}})
	if err != nil {
		t.Fatal(err)
	}
	saveSize(t, p, 12, 20, "convergence_zoom", "Total", "Iteration", "15")
	p, err = Convergence(last.History, ConvergenceOptions{Lines: []string{"X", "Z"}, Scale: true, Beta: 0.5})
	save(t, p, err, "convergence_scaled", "X", "Z")
	for _, opts := range []ConvergenceOptions{{Lines: []string{"W"}}, {Zoom: [2]int{60, 70}}, {Lines: []string{"Y"}, Scale: true}} {
		if _, err := Convergence(last.History, opts); err == nil {
			t.Errorf("%v was drawn", opts)
		}
	}
	to := t.TempDir()
	if err := SaveConvergence(results[:3], to, ConvergenceOptions{Scale: true}); err != nil {
		t.Fatal(err)
	}
	files, err := filepath.Glob(filepath.Join(to, "convergence_alpha_0_beta_*.pdf"))
	if err != nil || len(files) != 3 {
		t.Errorf("got the files %q, %v", files, err)
	}
}

func TestDiscovery(t *testing.T) {
	c, err := decoflex.ReadCells(folder+"counts.mtx", folder+"genes.txt", folder+"cells.tsv", "type", "sample")
	if err != nil {
		t.Fatal(err)
	}
	opts := decoflex.DefaultDiscoverOptions()
	opts.LogFCThreshold = 1
	tree, err := decoflex.Discover(c, nil, opts)
	if err != nil {
		t.Fatal(err)
	}
	plots, err := Discovery(tree)
	if err != nil {
		t.Fatal(err)
	}
	if len(plots) != 3 {
		t.Errorf("got %d plots of %v", len(plots), tree)
	}
	for i, p := range plots {
		saveSize(t, p, 32, 10, fmt.Sprint("discovery_", i), "Cut in 2 groups", "Cell types", "Groups")
	}
	saveSize(t, plots[0], 32, 10, "discovery_0", "B2 and 3 more", "A2+A3+X1")
	if _, err := Discovery(decoflex.NewNode([]string{"A", "B"})); err == nil {
		t.Error("a tree that was not discovered was drawn")
	}
}

func TestSimilarProfiles(t *testing.T) {
	for _, types := range [][]string{{"A"}, {"A", "B"}} {
		reference := decoflex.NewTable([]string{"g1", "g2", "g3"}, types)
		for i := range reference.Data {
			reference.Data[i] = float64(i / len(types))
		}
		p, err := Correlations(reference)
		save(t, p, err, fmt.Sprint("similar_", len(types)), "A", "1.00")
	}
}
