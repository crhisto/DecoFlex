# A splits into (A1, A2) and A3, a leaf with one cell type.
simulated <- simulate_single_cells()
eset <- simulated$eset
celltypes <- colnames(simulated$profiles)
hierarchy <- node(0, 1, celltypes, list(
  `1` = node(1, 1, c("A1", "A2", "A3"), list(`1` = node(2, 1, c("A1", "A2")),
                                             `2` = node(2, 2, "A3"))),
  `2` = node(1, 2, c("B1", "B2"))))
deconvolute <- function(bulk, x = eset, ...) {
  quietly(run_deconvolution_tree_guided_recursive(
    bulk_data = bulk, single_cell_data_exp = x, sub_clusters_var = "celltype",
    hierarchy = hierarchy, sample = "sample", reference_type = "basis", ...))
}

test_that("The proportions of all the leaves are recovered", {
  skip_without_nmmflex()
  bulk <- simulate_bulk(simulated$profiles)
  result <- deconvolute(bulk$bulk, include_other_branches = TRUE)
  proportions <- result$back_propagation_proportions_top_detailed

  expect_setequal(rownames(proportions), celltypes)
  expect_equal(unname(colSums(proportions)), rep(1, 6))
  expect_lt(mean_error(proportions, bulk$proportions), 0.02)
})

test_that("The other branches in the reference reduce the error", {
  skip_without_nmmflex()
  # The genes of A1 and B1 are also expressed, less, in one type of the other
  # branch, where the reference of the branch does not see them.
  profiles <- simulated$profiles
  profiles[1:20, "B2"] <- 10
  profiles[61:80, "A3"] <- 10
  set.seed(1)
  counts <- matrix(rpois(length(eset$celltype) * nrow(profiles),
                         profiles[, eset$celltype]), nrow = nrow(profiles),
                   dimnames = dimnames(Biobase::exprs(eset)))
  x <- getESET(counts, fdata = rownames(counts), pdata = Biobase::pData(eset))
  bulk <- simulate_bulk(profiles)
  alone <- deconvolute(bulk$bulk, x)
  with_others <- deconvolute(bulk$bulk, x, include_other_branches = TRUE)
  error <- function(result) {
    mean_error(result$back_propagation_proportions_top_detailed,
               bulk$proportions)
  }

  expect_lt(error(with_others), error(alone) / 2)
  # The result of each level still has only its own groups.
  h <- with_others$deco_results_list$subcluster_level_1_leaf_2$
    result_deco_top_cluster$h
  expect_equal(rownames(h), c("B1", "B2"))
  expect_equal(unname(colSums(h)), rep(1, 6))
})

test_that("The type of reference is used at every level", {
  skip_without_nmmflex()
  bulk <- simulate_bulk(simulated$profiles)
  result <- deconvolute(bulk$bulk)
  basis <- quietly(decoflex_build_cell_reference(
    eset, ct.sub = c("B1", "B2"), ct.varname = "celltype", sample = "sample",
    reference_type = "basis"))$basis
  w <- as.matrix(result$deco_results_list$subcluster_level_1_leaf_2$
                   result_deco_top_cluster$w)

  expect_equal(w, basis[rownames(w), colnames(w)])
})

test_that("One bulk sample with any name can be deconvoluted", {
  skip_without_nmmflex()
  bulk <- simulate_bulk(simulated$profiles, samples = "4W-patient 1")
  result <- deconvolute(bulk$bulk, include_other_branches = TRUE)

  expect_lt(mean_error(result$back_propagation_proportions_top_detailed,
                       bulk$proportions), 0.03)
})

test_that("Groups that a sample does not have get no proportion", {
  skip_without_nmmflex()
  bulk <- simulated$profiles[, c("A1", "B1")]
  result <- deconvolute(bulk, include_other_branches = TRUE)
  proportions <- result$back_propagation_proportions_top_detailed

  expect_false(anyNA(proportions))
  expect_lt(max(proportions[c("B1", "B2"), "A1"]), 0.02)
  expect_lt(max(proportions[c("A1", "A2", "A3"), "B1"]), 0.02)
})

test_that("Back propagation scales each sample by its own proportion", {
  level <- cbind(s1 = c(a = 0.5, b = 0.5), s2 = c(0.2, 0.8))
  expected <- cbind(s1 = c(a = 0.3, b = 0.3), s2 = c(0.08, 0.32))

  expect_equal(calculate_prop_back_propagation(c(s1 = 0.6, s2 = 0.4), level),
               expected)
  expect_equal(calculate_prop_back_propagation(data.frame(s1 = 0.6, s2 = 0.4),
                                               level), expected)
})

test_that("A sample without expression has no proportions in the whole tree", {
  skip_without_nmmflex()
  bulk <- simulate_bulk(simulated$profiles)
  bulk$bulk[, "bulk2"] <- 0
  for (include_other_branches in c(FALSE, TRUE)) {
    result <- suppressWarnings(deconvolute(
      bulk$bulk, include_other_branches = include_other_branches))
    proportions <- result$back_propagation_proportions_top_detailed

    expect_true(all(is.na(proportions$bulk2)))
    expect_equal(unname(colSums(proportions[, -2])), rep(1, 5))
  }
})
