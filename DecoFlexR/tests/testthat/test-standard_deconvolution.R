profiles <- simulate_single_cells()$profiles
simulated <- simulate_bulk(profiles)

test_that("The proportions of a mixture are recovered", {
  skip_without_nmmflex()
  result <- quietly(run_standard_deconvolution(simulated$bulk, profiles))

  expect_lt(mean_error(result$h, simulated$proportions), 0.001)
})

test_that("The names of samples and cell types are not changed", {
  skip_without_nmmflex()
  colnames(profiles) <- c("CD4+ T", "CD8+ T", "NK-like", "4-B", "B2")
  simulated <- simulate_bulk(profiles, samples = c("4W", "patient-1", "s 3"))
  result <- quietly(run_standard_deconvolution(simulated$bulk, profiles))

  expect_lt(mean_error(result$h, simulated$proportions), 0.001)
})

test_that("The bulk data can be a data frame or a sparse matrix", {
  skip_without_nmmflex()
  for (bulk in list(as.data.frame(simulated$bulk),
                    Matrix::Matrix(simulated$bulk, sparse = TRUE))) {
    result <- quietly(run_standard_deconvolution(bulk, profiles))
    expect_lt(mean_error(result$h, simulated$proportions), 0.001)
  }
})

test_that("Genes are matched by name and limited to the markers", {
  skip_without_nmmflex()
  markers <- rownames(profiles)[1:100]
  result <- quietly(run_standard_deconvolution(
    simulated$bulk[rev(rownames(profiles)[-(1:5)]), ], profiles,
    markers = markers))

  expect_setequal(rownames(result$w), markers[-(1:5)])
  expect_lt(mean_error(result$h, simulated$proportions), 0.001)
})

test_that("One marker gene is enough to run", {
  skip_without_nmmflex()
  result <- quietly(run_standard_deconvolution(simulated$bulk, profiles,
                                               markers = "gene1"))

  expect_equal(dim(result$h), c(5, 6))
})

test_that("Data without common genes stops with a clear error", {
  rownames(profiles) <- paste0("other", seq_len(nrow(profiles)))

  expect_error(run_standard_deconvolution(simulated$bulk, profiles),
               "any gene in common")
})

test_that("A sample without expression in the markers has no proportions", {
  skip_without_nmmflex()
  simulated$bulk[1:100, "bulk2"] <- 0
  expect_warning(
    result <- quietly(run_standard_deconvolution(simulated$bulk, profiles,
                                                 markers = rownames(profiles)[1:100])),
    "bulk2")

  expect_true(all(is.na(result$h$bulk2)))
  others <- setdiff(colnames(simulated$proportions), "bulk2")
  expect_lt(mean_error(result$h, simulated$proportions[, others]), 0.001)
})
