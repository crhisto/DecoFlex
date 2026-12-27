# To-do list

[DecoFlexR](DecoFlexR) is the reference version. The versions in [Python](DecoFlexPy),
[Go](DecoFlexGo) and [Rust](DecoFlexRust) have the deconvolution, the references, the
markers, the trees, the simulation, the metrics and the plots. This is what they do not
have, and what is pending in the project.

## Pending

- [ ] Python, Go and Rust: the marker test `MAST`. There are no libraries with its model in
      these languages.
- [ ] Publish NMMFlex in PyPI and crates.io. Both require it before the Python and Rust
      versions of DecoFlex can be published there.
- [ ] Tag versions, so that `go install ...@latest` and the others install a fixed one.

## In another place, or not planned

| In R | In Python, Go and Rust |
|---|---|
| X, Y and Z together, and grid search (`run_complete_deconvolution`, `run_grid_search`) | They are functions of NMMFlex in each language. The plots of DecoFlex draw their results |
| Model of a grid search with a given alpha and beta (`choose_model_from_grid_search_object`) | Each result has its alpha and beta |
| Two levels (`run_deconvolution_tree_guided`) | A tree with two levels |
| Own global markers (`global_markers_object`, `tree_information`) | They are always calculated from the data, as R does in the first level |
| Images while the tree is found (`verbose`) | `plot_discovery` in Python, `plots.Discovery` in Go and `plots::discovery` in Rust, with the tree that was found |
| Order of the columns `cluster_N` (`order_*`), and `calculate_sparseness_matrix` | Not planned |

## Libraries

| For | Python | Go | Rust |
|---|---|---|---|
| Deconvolution | NMMFlex | NMMFlexGo | NMMFlexRust |
| Special functions of the marker tests | SciPy | gonum | special |
| Random numbers of R (`threshold_cut`) | NumPy | gonum | rand_mt |
| `.h5ad` files | anndata | scigolib/hdf5 | hdf5-pure |
| Compressed files | anndata, pandas | standard library, and DecoFlex for LZF | flate2 |
| Clustering of the discovered tree | SciPy | DecoFlex | DecoFlex |
| Plots | matplotlib | gonum/plot | plotters, and svg2pdf for PDF |

Go reads LZF by itself because hdf5 0.16.1 still decodes it wrong. `h5ad/lzf.go` can be
removed when the library is fixed.

The regressions of the marker tests (`negbinom`, `poisson` and `LR`) are part of DecoFlex in
the three languages, although there are libraries with some of them: the p-values of the genes
that are only in one of the sides depend on where the iterations stop, so they have to be the
ones of R.

## Known differences

- The plots have the parts of the ones of R, with other colors. When only alpha or beta
  changes, the divergence and its change are in two plots, because their scales differ.
- The `t` test of Seurat fails, and with it the whole cell type, if a gene has the same value
  in all the cells of both sides. The other versions only leave that gene out.
- p-values below 1e-300 can have fewer correct digits, or be 0, in some of the versions.
- Python uses the clustering of SciPy, with its names. It does not have `ward.D`, and its
  `centroid` and `median` start from the squared distances, which R does not do.
