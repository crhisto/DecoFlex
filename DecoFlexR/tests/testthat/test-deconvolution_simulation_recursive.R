simulated <- simulate_single_cells(sample_var = "donor",
                                   samples = c("donor-1", "donor-2", "d3"))
eset <- simulated$eset
celltypes <- colnames(simulated$profiles)
hierarchy <- list(`1` = node(0, 1, celltypes, list(
  `1` = node(1, 1, c("A1", "A2", "A3")), `2` = node(1, 2, c("B1", "B2")))))
simulate_tree <- function(...) {
  quietly(run_deconvolution_simulation_generic_recursive(
    single_cell_data_exp = eset, hierarchy = hierarchy,
    sub_clusters_var = "celltype", sample = "donor", ...))
}
truth <- function(result) t(unclass(result$pseudo.bulk.data$truep))

test_that("The recursive simulation recovers the proportions", {
  skip_without_nmmflex()
  result <- simulate_tree()

  expect_lt(mean_error(
    result$result_deco$back_propagation_proportions_top_detailed,
    truth(result)), 0.05)
  expect_false(is.null(
    result$result_deco$result_deco_top_cluster$simulation_metrics))
})

test_that("The recursive simulation uses filter_markers and other options", {
  skip_without_nmmflex()
  filtered <- paste0("gene", 1:15)
  result <- simulate_tree(filter_markers = filtered, minimum_markers = 6)
  selection <- result$result_deco$deco_results_list$subcluster_level_1_leaf_1$
    markers.top.clusters.object

  expect_false(any(filtered %in% selection$total_markers))
  expect_gte(length(selection$total_markers), 5 + 6 + 6)
})

test_that("The two level simulation uses the given variable of samples", {
  skip_without_nmmflex()
  arguments <- list(single_cell_data_exp = eset, top_clusters_var = "group",
                    top_clusters_list = c("A", "B"),
                    sub_clusters_var = "celltype",
                    sub_clusters_list = celltypes, sample = "donor")

  for (simulation in list(run_deconvolution_simulation,
                          run_deconvolution_simulation_generic)) {
    result <- quietly(do.call(simulation, arguments))
    expect_lt(mean_error(result$result_deco$proportions, truth(result)), 0.05)
  }
})

test_that("The two level simulation accepts a group with one cell type", {
  skip_without_nmmflex()
  one_type <- eset[, eset$celltype != "B2"]
  result <- quietly(run_deconvolution_simulation_generic(
    one_type, top_clusters_var = "group", top_clusters_list = c("A", "B"),
    sub_clusters_var = "celltype", sub_clusters_list = celltypes[1:4],
    sample = "donor"))

  expect_equal(unlist(result$result_deco$proportions["B1", ]),
               unlist(result$result_deco$result_deco_top_cluster$h["B", ]))
  expect_lt(mean_error(result$result_deco$proportions, truth(result)), 0.05)
})

test_that("The two level deconvolution uses the chosen test at both levels", {
  skip_without_nmmflex()
  bulk <- simulate_bulk(simulated$profiles)
  p_values <- function(test) {
    result <- quietly(run_deconvolution_tree_guided(
      bulk_data = bulk$bulk, single_cell_data_exp = eset,
      top_clusters_var = "group", top_clusters_list = c("A", "B"),
      sub_clusters_var = "celltype", sub_clusters_list = celltypes,
      sample = "donor", test.use.value = test,
      delete_shared_level_markers = FALSE))
    list(result$markers.top.clusters.object$list_markers$A$p_val,
         result$deco_results_list$A$markers_subclusters.object$A1$p_val)
  }
  with_t <- p_values("t")
  with_wilcox <- p_values("wilcox")

  expect_false(identical(with_t[[1]], with_wilcox[[1]]))
  expect_false(identical(with_t[[2]], with_wilcox[[2]]))
})
