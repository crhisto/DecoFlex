grid <- lapply(list(c(0, 0), c(0.1, 0), c(0.1, 1)), function(x) {
  list(alpha = x[1], beta = x[2], divergence_value = 90,
       delta_divergence_value = 0.1,
       running_info = data.frame(
         iteration = 1:3, divergence_value_x = 3:1, divergence_value_y = 3:1,
         divergence_value_z = 3:1, divergence_value = 9:7,
         delta_divergence_value = c(1, 0.5, 0.1)))
})

test_that("A model is chosen by alpha, by beta or by both", {
  choose <- function(...) quietly(choose_model_from_grid_search_object(grid,
                                                                       ...))

  expect_identical(choose(alpha = 0.1, beta = 1), grid[[3]])
  expect_identical(choose(alpha = 0.1), grid[[2]])
  expect_identical(choose(beta = 1), grid[[3]])
  expect_null(choose(alpha = 5, beta = 1))
})

test_that("The legend has the colours of the lines", {
  summary <- quietly(create_dataframe_results_multiple_deconvolutions(grid))
  built <- ggplot2::ggplot_build(
    performance_plot_multiple_deconvolutions(summary))
  scale <- built$plot$scales$get_scales("colour")
  legend <- setNames(scale$map(scale$get_breaks()), scale$get_labels())

  expect_equal(unique(built$data[[1]]$colour), legend[["divergence"]])
  expect_equal(unique(built$data[[2]]$colour), legend[["delta_divergence"]])
})

test_that("A plot is saved in the given folder, with one size or none", {
  folder <- withr::local_tempdir()
  plot <- ggplot2::ggplot()
  save_plot_as_pdf(plot, "default.pdf", path = folder)
  save_plot_as_pdf(plot, "wide.pdf", width.parameter = 12,
                   path = paste0(folder, "/"))
  withr::with_dir(folder, save_plot_as_pdf(plot, "current_folder.pdf"))

  expect_setequal(list.files(folder),
                  c("default.pdf", "wide.pdf", "current_folder.pdf"))
})

test_that("Only the plots of the chosen models are saved", {
  folder <- withr::local_tempdir()
  withr::local_pdf(NULL)
  plot_performance_for_each_model(grid, alpha = 0.1, save.pdf = TRUE,
                                  path.pdf = folder)

  expect_setequal(list.files(folder),
                  paste0("summary_no_scaled_divergence_performance_alpha_0.1",
                         "_beta_", 0:1, ".pdf"))
})

test_that("Performance metrics compare by name", {
  truth <- rbind(A = c(s1 = 0.6, s2 = 0.3), B = c(0.4, 0.7))
  estimated <- rbind(A = c(s1 = 0.5, s2 = 0.3), B = c(0.5, 0.7))
  metrics <- performance_metrics_general(truth[2:1, 2:1], estimated)

  expect_equal(metrics$pm_clusters$mAD, 0.05)
  expect_equal(metrics$pm_clusters$RMSD, sqrt(0.005))
  expect_equal(metrics$pm_samples$mAD_by_sample, c(s1 = 0.1, s2 = 0))
})

test_that("Sparseness is the percentage of zeros", {
  expect_equal(calculate_sparseness_matrix(matrix(c(0, 0, 0, 5), 2)), 75)
})
