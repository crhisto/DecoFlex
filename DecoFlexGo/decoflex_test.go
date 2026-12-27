package decoflex

import (
	"bufio"
	"math"
	"os"
	"slices"
	"strconv"
	"strings"
	"testing"
)

const folder = "../reference_cases/"

var types = []string{"A1", "A2", "A3", "B1", "B2", "C1"}

// testCase is a deconvolution of cases.txt with its answers.
type testCase struct {
	name, tree, options string
	records             [][]string
}

func readCases(t *testing.T) (records [][]string, cases []*testCase) {
	t.Helper()
	file, err := os.Open(folder + "cases.txt")
	if err != nil {
		t.Fatal(err)
	}
	defer file.Close()
	lines := bufio.NewScanner(file)
	lines.Buffer(nil, 1<<20)
	for lines.Scan() {
		f := strings.Split(lines.Text(), "\t")
		switch f[0] {
		case "case":
			cases = append(cases, &testCase{name: f[1], tree: f[2], options: f[3]})
		case "group", "markers", "level", "proportions":
			last := cases[len(cases)-1]
			last.records = append(last.records, f)
		default:
			records = append(records, f)
		}
	}
	return records, cases
}

func numbers(t *testing.T, text string) []float64 {
	t.Helper()
	var out []float64
	for _, f := range strings.Fields(text) {
		v, err := strconv.ParseFloat(f, 64)
		if err != nil {
			t.Fatal(err)
		}
		out = append(out, v)
	}
	return out
}

// readTestCells has only the cells of the types of the trees, unless all.
func readTestCells(t *testing.T, sample string, all bool) *Cells {
	t.Helper()
	if sample == "one_sample" {
		sample = ""
	}
	c, err := ReadCells(folder+"counts.mtx", folder+"genes.txt", folder+"cells.tsv", "type", sample)
	if err != nil {
		t.Fatal(err)
	}
	for i, name := range c.Types {
		if name == "X1" && !all {
			c.Types[i] = ""
		}
	}
	return c
}

func close(t *testing.T, what string, got, want []float64, absolute, relative float64) {
	t.Helper()
	if len(got) != len(want) {
		t.Fatalf("%s: got %d values, want %d", what, len(got), len(want))
	}
	for i := range got {
		if !(math.Abs(got[i]-want[i]) <= absolute+relative*math.Abs(want[i])) {
			t.Errorf("%s: got %v, want %v", what, got, want)
			return
		}
	}
}

func equal(t *testing.T, what string, got, want []string) {
	t.Helper()
	if !slices.Equal(got, want) {
		t.Errorf("%s:\ngot  %q\nwant %q", what, got, want)
	}
}

func testOptions(t *testing.T, text string) (opts Options, sample string) {
	t.Helper()
	opts, sample = DefaultOptions(), "sample"
	opts.LogFCThreshold, opts.DeltaThreshold, opts.MaxIterations = 1, 1e-12, 50000
	for _, option := range strings.Fields(text) {
		name, value, _ := strings.Cut(option, "=")
		number, _ := strconv.ParseFloat(value, 64)
		yes := value == "TRUE"
		switch name {
		case "sample":
			sample = value
		case "reference_type":
			opts.Reference = Basis
		case "include_other_branches":
			opts.IncludeOtherBranches = yes
		case "deconvolute_just_top":
			opts.JustTop = yes
		case "delete_shared_level_markers":
			opts.DeleteSharedLevelMarkers = yes
		case "delete_shared_internal_markers":
			opts.DeleteSharedInternalMarkers = yes
		case "use_global_makers":
			opts.UseGlobalMarkers = yes
		case "use_min_cor_strategy":
			opts.AllMarkers = !yes
		case "percentile_markers":
			opts.PercentileMarkers = number
		case "percentile_markers.min_corr":
			opts.PercentileMinCorr = number
		case "minimum_markers":
			opts.MinimumMarkers = int(number)
		case "min_delta_cor_threshold":
			opts.MinDeltaCorThreshold = number
		case "ordering_strategy":
			opts.FoldChangeFirst = value == "foldchange_pvalue"
		case "filter_markers":
			opts.FilterMarkers = strings.Split(value, ",")
		default:
			t.Fatalf("unknown option %s", name)
		}
	}
	return opts, sample
}

// The answers must be the ones of the R version, see reference_cases/generate.R.
func TestDeconvolution(t *testing.T) {
	_, cases := readCases(t)
	bulk, err := ReadTable(folder + "bulk.tsv")
	if err != nil {
		t.Fatal(err)
	}
	for _, test := range cases {
		t.Run(test.name, func(t *testing.T) {
			opts, sample := testOptions(t, test.options)
			tree, err := ParseTree(test.tree)
			if err != nil {
				t.Fatal(err)
			}
			result, err := DeconvolveTree(bulk, readTestCells(t, sample, false), tree, nil, opts)
			if err != nil {
				t.Fatal(err)
			}
			levels := map[string]*Level{}
			var visit func(level *Level, node *Node, path string)
			visit = func(level *Level, node *Node, path string) {
				levels[path] = level
				for i, child := range node.Children {
					for _, below := range level.Children {
						if below.Name == child.Name {
							visit(below, child, path+"."+strconv.Itoa(i+1))
						}
					}
				}
			}
			visit(result, tree, "0")

			nLevels, nProportions := 0, 0
			for _, r := range test.records {
				switch r[0] {
				case "group":
					level := levels[r[1]]
					i := slices.IndexFunc(level.MarkersByGroup, func(g GroupMarkers) bool { return g.Group == r[2] })
					if i < 0 {
						t.Fatalf("no markers of %s", r[2])
					}
					equal(t, r[1]+" "+r[2], level.MarkersByGroup[i].genes(), strings.Fields(r[3]))
				case "markers":
					nLevels++
					equal(t, r[1], levels[r[1]].Markers, strings.Fields(r[2]))
				case "level":
					relative := levels[r[1]].Relative
					close(t, r[1]+" "+r[2], relative.Row(slices.Index(relative.Rows, r[2])), numbers(t, r[3]), 2e-5, 0)
				case "proportions":
					nProportions++
					if opts.JustTop { // R names the groups in another way
						continue
					}
					close(t, r[1], result.Proportions.Row(slices.Index(result.Proportions.Rows, r[1])), numbers(t, r[2]), 2e-5, 0)
				}
			}
			if nLevels != len(levels) || nProportions != len(result.Proportions.Rows) {
				t.Errorf("got %d levels and %d proportions, want %d and %d", len(levels),
					len(result.Proportions.Rows), nLevels, nProportions)
			}
		})
	}
}

func TestReference(t *testing.T) {
	records, _ := readCases(t)
	for _, sample := range []string{"sample", "one_sample"} {
		for name, kind := range map[string]ReferenceType{"basis": Basis, "basis.mvw": BasisMVW} {
			reference, err := BuildReference(readTestCells(t, sample, false), types, kind)
			if err != nil {
				t.Fatal(err)
			}
			row := 0
			for _, r := range records {
				if r[0] == "basis" && r[1] == sample && r[2] == name {
					if reference.Rows[row] != r[3] {
						t.Fatalf("got the gene %s, want %s", reference.Rows[row], r[3])
					}
					close(t, r[3], reference.Row(row), numbers(t, r[4]), 0, 1e-9)
					row++
				}
			}
			if row != len(reference.Rows) {
				t.Errorf("got %d genes, want %d", len(reference.Rows), row)
			}
		}
	}
}

func TestWilcoxon(t *testing.T) {
	records, _ := readCases(t)
	opts := DefaultOptions()
	opts.LogFCThreshold, opts.PValueAdj = 0.25, 2
	found, err := FindMarkers(readTestCells(t, "", false), types, opts)
	if err != nil {
		t.Fatal(err)
	}
	got := map[string]Marker{}
	for _, g := range found {
		if g.Group == "A1" || g.Group == "C1" {
			for _, m := range g.Markers {
				got[g.Group+m.Gene] = m
			}
		}
	}
	n := 0
	for _, r := range records {
		if r[0] == "test" {
			n++
			m := got[r[1]+r[2]]
			close(t, r[1]+" "+r[2], []float64{m.PValue, m.Log2FoldChange, m.PValueAdj}, numbers(t, r[3]), 0, 1e-9)
		}
	}
	if n != len(got) {
		t.Errorf("got %d genes, want %d", len(got), n)
	}
}

func TestDiscover(t *testing.T) {
	records, _ := readCases(t)
	for _, r := range records {
		if r[0] != "discovery" {
			continue
		}
		opts := DefaultDiscoverOptions()
		opts.LogFCThreshold = 1
		opts.MaxK, _ = strconv.Atoi(r[1])
		tree, err := Discover(readTestCells(t, "sample", false), nil, opts)
		if err != nil {
			t.Fatal(err)
		}
		equal(t, "tree", []string{tree.String()}, []string{r[2]})
		close(t, "correlation", []float64{tree.JointCorrelation}, numbers(t, r[3]), 0, 1e-9)
	}
}

func TestPseudoBulkAndSimulation(t *testing.T) {
	records, _ := readCases(t)
	c := readTestCells(t, "sample", true)
	tree, _ := ParseTree("((A1,A2,A3),(B1,B2),C1)")
	opts := DefaultOptions()
	opts.LogFCThreshold = 1
	level, bulk, truth, err := Simulate(c, tree, opts)
	if err != nil {
		t.Fatal(err)
	}
	for _, r := range records {
		table := map[string]*Table{"bulk": bulk, "truth": truth}[r[0]]
		if table == nil {
			continue
		}
		row, err := table.Select([]string{r[1]}, []string{"s1", "s2", "s3"})
		if err != nil {
			t.Fatal(err)
		}
		close(t, r[1], row.Data, numbers(t, r[2]), 0, 1e-9)
	}
	if level.Metrics.RMSD > 0.15 || len(level.Metrics.Samples) != 3 {
		t.Errorf("got the metrics %+v", level.Metrics)
	}
}

func TestEvaluate(t *testing.T) {
	records, cases := readCases(t)
	samples := []string{"1", "2", "3", "4", "5"}
	truth, estimated := NewTable(types, samples), NewTable(types, samples)
	for _, r := range records {
		if r[0] == "mix" {
			copy(truth.Row(slices.Index(types, r[1])), numbers(t, r[2]))
		}
	}
	for _, test := range cases {
		for _, r := range test.records {
			if test.name == "others" && r[0] == "proportions" {
				for j, v := range numbers(t, r[2]) {
					estimated.Set(slices.Index(types, r[1]), j, math.Round(v*1000)/1000)
				}
			}
		}
	}
	m, err := Evaluate(truth, estimated)
	if err != nil {
		t.Fatal(err)
	}
	got := map[string][]float64{"RMSD": {m.RMSD}, "mAD": {m.MAD}, "Pearson": {m.Pearson}}
	for _, a := range m.CellTypes {
		got["RMSD_by_sample"] = append(got["RMSD_by_sample"], a.RMSD)
		got["mAD_by_sample"] = append(got["mAD_by_sample"], a.MAD)
		got["Pearson_by_sample"] = append(got["Pearson_by_sample"], a.Pearson)
	}
	for _, r := range records {
		if r[0] == "metric" {
			close(t, r[1], got[r[1]], numbers(t, r[2]), 0, 1e-9)
		}
	}
}

func TestParseTree(t *testing.T) {
	tree, err := ParseTree(" ((T cell, NK-cell), ((B1,B2),B3) ,C1);")
	if err != nil {
		t.Fatal(err)
	}
	equal(t, "tree", []string{tree.String()}, []string{"((T cell,NK-cell),((B1,B2),B3),C1)"})
	if tree.Children[0].Children != nil {
		t.Error("a node with only cell types must be a leaf")
	}
	for _, bad := range []string{"((A,B),C", "(A,B))", "(A,,B)", "", "(A)(B)"} {
		if _, err := ParseTree(bad); err == nil {
			t.Errorf("%q must be an error", bad)
		}
	}
}

func TestOptions(t *testing.T) {
	c := readTestCells(t, "sample", false)
	bulk, err := ReadTable(folder + "bulk.tsv")
	if err != nil {
		t.Fatal(err)
	}
	deconvolve := func(tree *Node, change func(*Options)) (*Level, error) {
		opts := DefaultOptions()
		opts.LogFCThreshold = 1
		change(&opts)
		return DeconvolveTree(bulk, c, tree, nil, opts)
	}
	parse := func(text string) *Node {
		tree, err := ParseTree(text)
		if err != nil {
			t.Fatal(err)
		}
		return tree
	}
	const text = "((A1,A2,A3),(B1,B2),C1)"
	nothing := func(*Options) {}

	markers := []string{"g1", "g8", "g15", "g22", "g29"}
	tree := parse(text)
	tree.Children[0].Adjust = func(o *Options) { o.Markers = markers }
	tree.Children[1].Whole = true
	result, err := deconvolve(tree, nothing)
	if err != nil {
		t.Fatal(err)
	}
	if len(result.Children) != 1 || len(result.Proportions.Rows) != 3 {
		t.Errorf("a whole node must not be divided: %q", result.Proportions.Rows)
	}
	equal(t, "markers", result.Children[0].Markers, markers)

	first, err := deconvolve(parse(text), func(o *Options) { o.Threads = 1 })
	if err != nil {
		t.Fatal(err)
	}
	second, err := deconvolve(parse(text), func(o *Options) { o.Threads = 7 })
	if err != nil {
		t.Fatal(err)
	}
	if !slices.Equal(first.Proportions.Data, second.Proportions.Data) {
		t.Error("the number of threads changes the results")
	}
	for s := range bulk.Cols {
		sum := 0.0
		for _, v := range first.Proportions.column(s) {
			sum += v
		}
		close(t, "sum", []float64{sum}, []float64{1}, 1e-9, 0)
	}

	empty, err := bulk.Select(nil, nil)
	if err != nil {
		t.Fatal(err)
	}
	for g := range empty.Rows {
		empty.Set(g, 1, 0)
	}
	for _, others := range []bool{false, true} {
		opts := DefaultOptions()
		opts.LogFCThreshold, opts.IncludeOtherBranches = 1, others
		found, err := DeconvolveTree(empty, c, parse(text), nil, opts)
		if err != nil {
			t.Fatal(err)
		}
		for i := range types {
			for s, v := range found.Proportions.Row(i) {
				if math.IsNaN(v) != (s == 1) {
					t.Errorf("an empty sample must be the only one with NaN: %v", found.Proportions.Row(i))
				}
			}
		}
	}

	for _, bad := range []struct {
		tree   *Node
		change func(*Options)
		want   string
	}{
		{parse("((A1,A2),(B1,X9))"), nothing, "not in the data"},
		{parse("((A1,A2),(A1,B1))"), nothing, "repeated"},
		{NewNode(types[:3], NewNode(types[:2])), nothing, "children"},
		{parse(text), func(o *Options) { o.LogFCThreshold = 20 }, "no marker genes"},
		{parse(text), func(o *Options) { o.AllMarkers, o.PercentileMarkers = true, 2 }, "PercentileMarkers"},
		{parse(text), func(o *Options) { o.Markers = []string{"none"} }, "any gene"},
	} {
		if _, err := deconvolve(bad.tree, bad.change); err == nil || !strings.Contains(err.Error(), bad.want) {
			t.Errorf("got the error %v, want %q", err, bad.want)
		}
	}
}
