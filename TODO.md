# To-do list

[DecoFlexR](DecoFlexR) is the reference version. The versions in [Python](DecoFlexPy),
[Go](DecoFlexGo) and [Rust](DecoFlexRust) have the complete deconvolution: reference,
markers, trees, discovery of trees, simulation and metrics. This is what they do not have
yet, and what is pending in the project.

## Not replicated from R

| In R | Python | Go | Rust |
|---|---|---|---|
| Plots: dendrograms, heatmaps and performance (`plot_*`, `save_plot_as_pdf`) | Pending | Pending | Pending |
| Other marker tests: `bimod`, `t`, `negbinom`, `poisson`, `LR` and `MAST` (`test.use.value`) | Pending | Pending | Pending |
| `marker_strategy`: `convert_inf_to_zero` and `threshold_cut` | Pending | Pending | Pending |
| X, Y and Z together, and grid search (`run_complete_deconvolution`, `run_grid_search`, `choose_model_from_grid_search_object`) | Use NMMFlex | Use NMMFlex | Use NMMFlex |
| Own cell sizes for the reference (`ct.cell.size`) | Pending | Pending | Pending |
| Own global markers and markers of the other branches (`global_markers_object`, `tree_information`) | Pending | Pending | Pending |
| Tables that compare several deconvolutions (`create_dataframe_results_multiple_deconvolutions`) | Pending | Pending | Pending |
| p-values between two conditions (`calculate_p_values_wt_vs_ko`), `calculate_sparseness_matrix` and `order_*` | Pending | Pending | Pending |
| Distance and linkage methods of the discovered tree | Done | Only Euclidean and average | Only Euclidean and average |

`run_deconvolution_tree_guided`, the version of R with two levels, is not planned: a tree
with two levels covers it.

- [ ] Python: plots with matplotlib, starting with the dendrogram of the tree.
- [ ] Go and Rust: read `.h5ad` and compressed (`.mtx.gz`) files.
- [ ] All: the other marker tests. Each one needs its own reference cases.
- [ ] All: `threshold_cut`. It takes a random sample of the cells, so the results can only
      be the same as in R by using its random number generator.

## Known differences

- A bulk sample without expression in any marker has `NaN` proportions in Python, Go and
  Rust. In R it has the -1 of NMMFlex, which the tree can turn into 1.
- Seurat changes `_` for `-` in the names of the genes, and R stops with an error when one
  of them is a marker. The other versions accept any name.
- With more than about 46,000 cells, Seurat uses another implementation of the Wilcoxon
  test, which was not compared.

## Pending in the project

- [ ] R: use `NA` for the bulk samples without expression in any marker.
- [ ] R: accept markers with `_` in their names.
- [ ] CI of R: install NMMFlex, so that the tests that need it are not skipped.
- [ ] CI of R: run `reference_cases/generate.R` and compare with `cases.txt`, to find
      changes in R that the other versions do not have.
- [ ] R: use the faster marker test and reference of the new versions. They take most of
      the time, see the [benchmarks](BENCHMARKS.md).
- [ ] Publish NMMFlex in PyPI and crates.io. Both require it before the Python and Rust
      versions of DecoFlex can be published there.
- [ ] Tag versions, so that `go install ...@latest` and the others install a fixed one.
