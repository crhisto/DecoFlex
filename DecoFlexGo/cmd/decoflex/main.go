// Command decoflex estimates the proportions of the cell types of bulk samples.
//
//	decoflex -counts counts.mtx -genes genes.txt -cells cells.tsv -type celltype \
//	    -sample donor -bulk bulk.tsv -tree "((T,NK),(B,Plasma),Mono)" > proportions.tsv
//
// The cells can also be in a file of AnnData: -h5ad cells.h5ad instead of -counts,
// -genes and -cells. Without -tree, it finds the tree and writes it to the standard error. Without
// -bulk, it only finds the tree.
package main

import (
	"flag"
	"fmt"
	"os"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
	"github.com/crhisto/DecoFlex/DecoFlexGo/h5ad"
)

func main() {
	if err := run(); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func run() error {
	opts := decoflex.DefaultDiscoverOptions()
	counts := flag.String("counts", "", "counts of the cells: Matrix Market file, genes x cells")
	genes := flag.String("genes", "", "names of the genes of the counts, one per line")
	cells := flag.String("cells", "", "table with the annotation of the cells, with header")
	adata := flag.String("h5ad", "", "file of AnnData with the cells, instead of the three above")
	layer := flag.String("layer", "", "layer of -h5ad with the counts, or raw (default: X)")
	cellType := flag.String("type", "celltype", "column of -cells or -h5ad with the cell types")
	sample := flag.String("sample", "", "column of -cells or -h5ad with the samples (default: a single sample)")
	bulk := flag.String("bulk", "", "table with the bulk data: genes x samples")
	treeText := flag.String("tree", "", "tree of cell types, like ((A1,A2),(B1,B2),C)")
	basis := flag.Bool("basis", false, "reference without the correction by the variance")
	flag.BoolVar(&opts.IncludeOtherBranches, "others", false, "add the cell types of the other branches to each reference")
	flag.BoolVar(&opts.DeleteSharedLevelMarkers, "delete-shared-level", false, "delete below a level the markers that its groups share")
	flag.BoolVar(&opts.DeleteSharedInternalMarkers, "delete-shared-internal", false, "delete the markers of several groups of a level")
	flag.BoolVar(&opts.UseGlobalMarkers, "global-markers", false, "use in the last levels the markers of all the cell types")
	flag.BoolVar(&opts.AllMarkers, "all-markers", false, "do not use the minimum correlation strategy")
	flag.Float64Var(&opts.LogFCThreshold, "logfc", opts.LogFCThreshold, "minimal log2 fold change of a marker")
	flag.Float64Var(&opts.PValueAdj, "p-adj", opts.PValueAdj, "maximal adjusted p-value of a marker")
	flag.StringVar((*string)(&opts.Test), "test", "wilcox", "test of the markers: wilcox, t, bimod, negbinom, poisson or LR")
	flag.StringVar((*string)(&opts.MarkerStrategy), "marker-strategy", "", "convert_inf_to_zero or threshold_cut")
	flag.IntVar(&opts.MinimumMarkers, "min-markers", opts.MinimumMarkers, "markers of each group that are always used")
	flag.Float64Var(&opts.MinDeltaCorThreshold, "min-delta-cor", opts.MinDeltaCorThreshold, "minimal reduction of the correlation")
	flag.IntVar(&opts.MaxK, "max-k", opts.MaxK, "maximal number of groups of a level of a discovered tree")
	flag.IntVar(&opts.MaxSingles, "max-singles", opts.MaxSingles, "maximal number of groups with one cell type in a level of a discovered tree")
	flag.StringVar((*string)(&opts.Distance), "distance", "euclidean", "distance of a discovered tree: euclidean, maximum, manhattan or canberra")
	flag.StringVar((*string)(&opts.Method), "linkage", "average", "way of joining the groups of a discovered tree, with the names of hclust in R")
	flag.IntVar(&opts.Threads, "threads", 0, "0 uses every CPU")
	flag.Parse()
	if *adata == "" && (*counts == "" || *genes == "" || *cells == "") {
		return fmt.Errorf("-counts, -genes and -cells, or -h5ad, are required. Use -help to see the options")
	}
	if *basis {
		opts.Reference = decoflex.Basis
	}

	var data *decoflex.Cells
	var err error
	if *adata != "" {
		data, err = h5ad.Read(*adata, *cellType, *sample, *layer)
	} else {
		data, err = decoflex.ReadCells(*counts, *genes, *cells, *cellType, *sample)
	}
	if err != nil {
		return err
	}
	var tree *decoflex.Node
	if *treeText != "" {
		tree, err = decoflex.ParseTree(*treeText)
	} else if tree, err = decoflex.Discover(data, nil, opts); err == nil {
		fmt.Fprintln(os.Stderr, tree)
	}
	if err != nil || *bulk == "" {
		return err
	}
	mixture, err := decoflex.ReadTable(*bulk)
	if err != nil {
		return err
	}
	level, err := decoflex.DeconvolveTree(mixture, data, tree, nil, opts.Options)
	if err != nil {
		return err
	}
	return level.Proportions.Write(os.Stdout, "celltype")
}
