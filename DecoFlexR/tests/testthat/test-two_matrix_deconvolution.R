# x = w h and y = a h, so both have the same proportions.
profiles <- simulate_single_cells()$profiles
simulated <- simulate_bulk(profiles)
set.seed(3)
a <- matrix(runif(30 * 5), nrow = 30,
            dimnames = list(paste0("site", 1:30), colnames(profiles)))
x <- as.data.frame(simulated$bulk)
y <- as.data.frame(a %*% simulated$proportions)

test_that("Both matrices are reconstructed with a known w", {
  skip_without_nmmflex()
  result <- quietly(run_complete_deconvolution(
    x_matrix = x, y_matrix = y, k = 5, alpha = 1,
    fixed_w = as.data.frame(profiles), max_iterations = 2000, verbose = FALSE))

  expect_lt(mean_error(result$h, simulated$proportions), 0.01)
  expect_equal(as.matrix(result$x_hat), as.matrix(x), tolerance = 0.01,
               ignore_attr = TRUE)
  expect_equal(as.matrix(result$y_hat), as.matrix(y), tolerance = 0.01,
               ignore_attr = TRUE)
})

test_that("The grid search has one model for each alpha", {
  skip_without_nmmflex()
  # The core matrix is the expression here, so it is explained by fixed_w.
  result <- quietly(run_grid_search(
    bulk_data_methylation = y, bulk_data_expression = x, k = 5,
    alpha_list = list(0.1, 1), beta_list = list(0),
    fixed_w = as.data.frame(profiles), max_iterations = 500, threads = 1,
    model_type = "core_expression"))

  expect_length(result, 2)
  expect_setequal(sapply(result, function(model) model$alpha), c(0.1, 1))
  for (model in result) {
    expect_equal(dim(model$x), dim(x))
    expect_lt(mean_error(model$h, simulated$proportions), 0.02)
  }
})

test_that("The grid search needs a valid type of model", {
  skip_without_nmmflex()
  expect_error(run_grid_search(y, x, k = 5, model_type = "expression"),
               "core_methylation")
})

test_that("An unknown cell type is estimated in the scale of the data", {
  skip_without_nmmflex()
  # The profile of the last cell type is not known.
  known <- as.data.frame(profiles)
  known[, 5] <- 0
  is_known <- as.data.frame(profiles)
  is_known[] <- rep(c(TRUE, TRUE, TRUE, TRUE, FALSE), each = nrow(profiles))
  reticulate::import("numpy")$random$seed(1L)
  result <- quietly(run_complete_deconvolution(
    x_matrix = x, k = 5, partial_w_fixed = known, w_mask_fixed = is_known,
    max_iterations = 600, verbose = FALSE))
  proportions <- as.matrix(result$h)
  dimnames(proportions) <- dimnames(simulated$proportions)

  expect_lt(mean_error(proportions, simulated$proportions), 0.05)
})
