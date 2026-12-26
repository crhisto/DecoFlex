# Two groups of cell types, A and B. Each cell type has 25 genes of its own,
# each group has 20, and gene1 to gene10 are high in one cell type of both. They
# are higher in A1, so that they are also global markers of it.
set.seed(1)
celltypes <- c("A1", "A2", "A3", "B1", "B2")
genes <- paste0("gene", 1:200)
profiles <- matrix(rgamma(200 * 5, 2, 2), nrow = 200,
                   dimnames = list(genes, celltypes))
shared_genes <- genes[1:10]
profiles[shared_genes, "A1"] <- 50
profiles[shared_genes, "B1"] <- 25
for (i in 1:5) profiles[10 + (i - 1) * 25 + 1:25, i] <- 25
profiles[136:155, c("A1", "A2", "A3")] <- 25
profiles[156:175, c("B1", "B2")] <- 25

celltype <- sample(celltypes, 500, replace = TRUE,
                   prob = c(.25, .2, .2, .2, .15))
counts <- matrix(rpois(200 * 500, profiles[, celltype]), nrow = 200,
                 dimnames = list(genes, paste0("cell", 1:500)))
eset <- getESET(counts, fdata = genes,
                pdata = data.frame(group = substr(celltype, 1, 1),
                                   celltype = celltype,
                                   sample = rep(paste0("s", 1:4), 125)))

skip_without_nmmflex <- function() {
  skip_if_not(reticulate::py_module_available("NMMFlex"),
              "NMMFlex is not installed")
}

quietly <- function(code) {
  capture.output(result <- suppressMessages(code))
  result
}

absolute_error <- function(proportions, pseudo_bulk) {
  truth <- t(unclass(pseudo_bulk$truep))
  abs(as.matrix(proportions)[celltypes, colnames(truth)] - truth[celltypes, ])
}

test_that("Markers shared by the groups of a level are found", {
  shared <- quietly(calculate_markers_level_intersection(
    single_cell_data_exp = eset,
    top_clusters_var = "group", sub_clusters_var = "celltype",
    top_clusters_list = c("A", "B"), sample = "sample"))

  expect_setequal(shared, shared_genes)
})

test_that("A cell type left without markers does not stop the selection", {
  markers <- list(B1 = data.frame(p_val = numeric()),
                  B2 = data.frame(p_val = rep(0, 3), row.names = genes[111:113]))
  result <- quietly(calculate_min_correlation_incremental_markers(
    list_markers = markers, reference = profiles))

  expect_equal(result$markers, genes[111:113])
})

test_that("The markers of the level are used if a type has no global ones", {
  basis <- quietly(decoflex_build_cell_reference(
    eset, ct.sub = c("A1", "A2"), ct.varname = "celltype",
    sample = "sample"))$basis
  select <- function(...) {
    quietly(calculate_markers(
      single_cell_data_exp = eset, reference = basis,
      group_clusters_var = "celltype", use_min_cor_strategy = TRUE,
      minimum_markers = 4, min_delta_cor_threshold = 0.05, ...))$total_markers
  }
  global_markers <- list(A1 = data.frame(p_val = 0, row.names = "gene11"))

  expect_equal(select(use_global_makers = TRUE,
                      global_markers_object = global_markers),
               select(use_global_makers = FALSE))
})

test_that("A simulation with the default options recovers the proportions", {
  skip_without_nmmflex()
  result <- quietly(run_deconvolution_simulation_generic(
    single_cell_data_exp = eset,
    top_clusters_var = "group", top_clusters_list = c("A", "B"),
    sub_clusters_var = "celltype", sub_clusters_list = celltypes,
    sample = "sample"))

  expect_lt(max(absolute_error(result$result_deco$proportions,
                               result$pseudo.bulk.data)), 0.05)
  markers <- lapply(result$result_deco$deco_results_list,
                    function(x) lapply(x$markers_subclusters.object, rownames))
  expect_gt(length(unlist(markers)), 0)
  expect_false(any(shared_genes %in% unlist(markers)))
})

# A splits into (A1, A2) and A3, so A1 is told apart from A2 two levels below
# the one where A and B are compared.
node <- function(level, leaf, celltype_list, children = NULL) {
  list(tree_level = level, leaf_number = leaf, celltype_list = celltype_list,
       next_level_clustering = children)
}
hierarchy <- node(0, 1, celltypes, list(
  `1` = node(1, 1, c("A1", "A2", "A3"), list(`1` = node(2, 1, c("A1", "A2")),
                                             `2` = node(2, 2, "A3"))),
  `2` = node(1, 2, c("B1", "B2"))))

# The markers of every deconvolution below the first one.
markers_below <- function(result) {
  levels <- Filter(function(x) !is.null(x$result_deco_top_cluster),
                   result$deco_results_list)
  do.call(c, lapply(unname(levels), function(x) {
    c(list(x$markers.top.clusters.object$total_markers), markers_below(x))
  }))
}

for (use_global_makers in c(FALSE, TRUE)) {
  test_that(paste("Shared markers are not used at any level of the tree,",
                  "use_global_makers =", use_global_makers), {
    skip_without_nmmflex()
    pseudo_bulk <- quietly(generateBulk_allcells(
      eset, ct.varname = "celltype", sample = "sample"))
    deconvolute <- function(delete_shared_level_markers) {
      quietly(run_deconvolution_tree_guided_recursive(
        bulk_data = data.frame(
          as.matrix(Biobase::exprs(pseudo_bulk$pseudo_eset))),
        single_cell_data_exp = eset, sub_clusters_var = "celltype",
        hierarchy = hierarchy, sample = "sample",
        delete_shared_level_markers = delete_shared_level_markers,
        use_global_makers = use_global_makers))
    }
    mean_error <- function(result) {
      mean(absolute_error(result$back_propagation_proportions_top_detailed,
                          pseudo_bulk))
    }
    kept <- deconvolute(FALSE)
    deleted <- deconvolute(TRUE)

    expect_length(markers_below(deleted), 3)
    expect_true(any(shared_genes %in% unlist(markers_below(kept))))
    expect_false(any(shared_genes %in% unlist(markers_below(deleted))))
    expect_lt(mean_error(deleted), mean_error(kept))
  })
}
