// Command bench measures this version for benchmarks/run.py: folder, name,
// repeats and threads.
package main

import (
	"encoding/json"
	"log"
	"os"
	"path/filepath"
	"strconv"
	"time"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
)

func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
}

func main() {
	folder, name := os.Args[1], os.Args[2]
	repeats, threads := must(strconv.Atoi(os.Args[3])), must(strconv.Atoi(os.Args[4]))
	file := func(name string) string { return filepath.Join(folder, name) }
	cells := must(decoflex.ReadCells(file("counts.mtx"), file("genes.txt"), file("cells.tsv"), "type", "sample"))
	bulk := must(decoflex.ReadTable(file("bulk.tsv")))
	tree := must(decoflex.ParseTree(string(must(os.ReadFile(file("tree.txt"))))))

	opts := decoflex.DefaultDiscoverOptions()
	opts.LogFCThreshold = 0.5
	opts.Threads = threads
	seconds := map[string][]float64{}
	measure := func(step string, work func()) {
		for range repeats {
			start := time.Now()
			work()
			seconds[step] = append(seconds[step], time.Since(start).Seconds())
		}
	}
	var result *decoflex.Level
	var markers []string
	for _, step := range []string{"tree", "others"} {
		opts.IncludeOtherBranches = step == "others"
		measure(step, func() {
			result = must(decoflex.DeconvolveTree(bulk, cells, tree, nil, opts.Options))
		})
		if step == "tree" {
			markers = result.Markers
		}
		out := must(os.Create(file(name + "." + step + ".tsv")))
		if err := result.Proportions.Write(out, "celltype"); err != nil {
			log.Fatal(err)
		}
		out.Close()
	}
	var found *decoflex.Node
	measure("discover", func() { found = must(decoflex.Discover(cells, nil, opts)) })
	text := must(json.Marshal(map[string]any{
		"seconds": seconds, "discovered": found.String(), "markers": markers}))
	if err := os.WriteFile(file(name+".json"), text, 0o644); err != nil {
		log.Fatal(err)
	}
}
