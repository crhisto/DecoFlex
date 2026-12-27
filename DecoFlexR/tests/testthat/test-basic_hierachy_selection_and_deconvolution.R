simulated <- simulate_single_cells(
  celltypes = c("A1", "A2", "A3", "B1", "B2", "B3", "C1", "C2"), n_cells = 400)
eset <- simulated$eset
# With all the genes, because the marker genes of a single cell type do not say
# which types are similar in these data.
discover <- function(...) {
  quietly(calculate_best_cluster_global(
    eset, var_cell_type = "celltype", var_sample = "sample",
    filter_main_markers = FALSE, ...))$tree_result$`1`
}

test_that("Cell types that share genes are in the same branch", {
  tree <- discover()

  expect_setequal(tree$celltype_list, unique(eset$celltype))
  branches <- lapply(tree$next_level_clustering, function(x) {
    unique(substr(x$celltype_list, 1, 1))
  })
  expect_gt(length(branches), 1)
  expect_setequal(unlist(branches), c("A", "B", "C"))
  expect_equal(anyDuplicated(unlist(branches)), 0)
})

test_that("The options of the clustering are used at every level", {
  tree <- discover(max_k_tried_hier_clustering = 2)

  # With two groups, one of them has at least the types of two letters.
  sizes <- sapply(tree$next_level_clustering,
                  function(x) length(x$celltype_list))
  expect_length(sizes, 2)
  deeper <- tree$next_level_clustering[[which.max(sizes)]]
  expect_length(deeper$next_level_clustering, 2)
  # There is one result for each k that was tried, and the first k is 2.
  expect_length(deeper$k_result_list, 2)
  deeper_method <- discover(max_k_tried_hier_clustering = 2,
                            hclust_method = "single")$
    next_level_clustering[[which.max(sizes)]]$optimum$hierar_clust$method
  expect_equal(deeper_method, "single")
})

test_that("The random state of the session is not changed without a seed", {
  set.seed(42)
  expected <- runif(1)
  set.seed(42)
  discover()

  expect_equal(runif(1), expected)
})

test_that("The whole process passes the options and finds the proportions", {
  skip_without_nmmflex()
  run <- function(...) {
    quietly(hierachy_selection_plus_deconvolution(
      eset, var_cell_type = "celltype", var_sample = "sample",
      filter_main_markers = FALSE, ...))
  }
  result <- run(max_k_tried_hier_clustering = 2)
  tree <- result$result.optimum.hierarchy$tree_result$`1`
  simulation <- result$deco.simulation.results

  expect_length(tree$next_level_clustering, 2)
  expect_lt(mean_error(
    simulation$result_deco$back_propagation_proportions_top_detailed,
    t(unclass(simulation$pseudo.bulk.data$truep))), 0.05)
  expect_error(run(hclust_method = "not_a_method"), "clustering method")
})

test_that("The line of the dendrogram cuts it into the groups", {
  withr::local_pdf(NULL)
  cut_height <- NULL
  local_mocked_bindings(abline = function(h, ...) cut_height <<- h,
                        .package = "graphics")
  clustering <- hclust(dist(c(1, 2, 10, 12, 30)))
  plot_hierarchical_clustering(clustering, k_value = 3,
                               fit_celltypes = cutree(clustering, k = 3))

  expect_length(unique(cutree(clustering, h = cut_height)), 3)
})
