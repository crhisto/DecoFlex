# x = w h, y = a h and z = w b, so z has other samples with the same profiles.
# z has as many samples as x, because NMMFlex versions of 2023 need it.
profiles <- simulate_single_cells()$profiles
simulated <- simulate_bulk(profiles)
set.seed(3)
a <- matrix(runif(30 * 5), nrow = 30,
            dimnames = list(paste0("site", 1:30), colnames(profiles)))
b <- matrix(runif(5 * 6), nrow = 5,
            dimnames = list(colnames(profiles), paste0("other", 1:6)))

test_that("The three matrices are reconstructed with a known w", {
  skip_without_nmmflex()
  data <- lapply(list(x = simulated$bulk, y = a %*% simulated$proportions,
                      z = profiles %*% b), as.data.frame)
  result <- quietly(run_complete_deconvolution(
    x_matrix = data$x, y_matrix = data$y, z_matrix = data$z, k = 5,
    alpha = 1, beta = 1, fixed_w = as.data.frame(profiles),
    max_iterations = 2000, verbose = FALSE))

  expect_lt(mean_error(result$h, simulated$proportions), 0.01)
  for (name in names(data)) {
    expect_equal(as.matrix(result[[paste0(name, "_hat")]]),
                 as.matrix(data[[name]]), tolerance = 0.01, ignore_attr = TRUE)
  }
})
