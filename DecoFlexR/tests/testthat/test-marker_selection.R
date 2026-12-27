simulated <- simulate_single_cells()
eset <- simulated$eset
profiles <- simulated$profiles
select_markers <- function(x = eset, ...) {
  calculate_markers(single_cell_data_exp = x, reference = profiles,
                    group_clusters_var = "celltype", verbose = FALSE, ...)
}

test_that("The markers of a cell type are the genes that only it expresses", {
  markers <- quietly(select_markers())$list_markers

  for (i in 1:5) {
    expect_setequal(rownames(markers[[colnames(profiles)[i]]]),
                    rownames(profiles)[(i - 1) * 20 + 1:20])
  }
})

test_that("marker_strategy = NULL is the default strategy", {
  expect_equal(quietly(select_markers(marker_strategy = NULL)),
               quietly(select_markers()))
})

test_that("A cell type with too few cells is skipped with a warning", {
  few_cells <- eset[, c(which(eset$celltype == "A1")[1:2],
                        which(eset$celltype != "A1"))]

  expect_warning(result <- quietly(select_markers(few_cells)), "A1")
  expect_setequal(names(result$list_markers), c("A2", "A3", "B1", "B2"))
})

test_that("Wrong options stop with a clear error", {
  expect_error(quietly(select_markers(test.use.value = "roc")),
               "not supported")
  expect_error(quietly(select_markers(percentile_markers = 75)),
               "percentile_markers must be")
  expect_error(quietly(select_markers(percentile_markers.min_corr = 75,
                                      use_min_cor_strategy = TRUE)),
               "percentile_markers.min_corr must be")
})

test_that("Filtering all the markers stops, instead of using all the genes", {
  for (use_min_cor_strategy in c(TRUE, FALSE)) {
    expect_error(
      quietly(select_markers(filter_markers = rownames(eset),
                             use_min_cor_strategy = use_min_cor_strategy)),
      "no marker genes left")
  }
})

test_that("Nothing is printed without verbose", {
  printed <- capture.output(messages <- capture_messages(
    markers <- select_markers(use_min_cor_strategy = TRUE)))

  expect_length(printed, 0)
  expect_length(messages, 0)
})

test_that("Each cell type keeps its minimum of markers", {
  # Without genes that reduce the correlation after the minimum ones.
  markers <- lapply(setNames(1:6, paste0("T", 1:6)), function(i) {
    data.frame(p_val = rep(0, 3), row.names = paste0("T", i, "_", 1:3))
  })
  markers$T6 <- markers$T6[1, , drop = FALSE]
  genes <- unlist(lapply(markers, rownames), use.names = FALSE)
  set.seed(1)
  reference <- matrix(runif(length(genes) * 6), ncol = 6,
                      dimnames = list(genes, names(markers)))
  result <- quietly(calculate_min_correlation_incremental_markers(
    list_markers = markers, reference = reference, minimum_markers = 3))

  expect_setequal(result$markers, genes)
})

test_that("Each added marker has one row in the table of correlations", {
  markers <- list(A1 = data.frame(p_val = 0, row.names = "gene1"),
                  A2 = data.frame(p_val = rep(0, 8),
                                  row.names = paste0("gene", 21:28)))
  result <- quietly(calculate_min_correlation_incremental_markers(
    list_markers = markers, reference = profiles))

  expect_equal(result$accumulative_corr_markers$gene, result$current_markers)
})

test_that("The options of a node of the hierarchy are used and reported", {
  hierarchy <- c(node(0, 1, colnames(profiles)),
                 list(parameters = list(minimum_markers = 7,
                                        param.logfc.threshold = 1.5,
                                        min_delta_cor_threshold = 0.9)))
  capture.output(messages <- capture_messages(
    result <- run_marker_selection_OMiC(
      single_cell_data_exp = eset, sub_clusters_var = "celltype",
      hierarchy = hierarchy, sample = "sample")))

  expect_match(messages, "minimum_markers.*: 7", all = FALSE)
  expect_match(messages, "param.logfc.threshold.*: 1.5", all = FALSE)
  expect_match(messages, "min_delta_cor_threshold.*: 0.9", all = FALSE)
  expect_equal(unname(c(table(result$accumulative_corr_markers$celltype[
    result$accumulative_corr_markers$reason_added ==
      "minimum_markers_parameter"]))), rep(7, 5))
})

test_that("The p-values are the ones of the tests of R", {
  values <- methods::as(Biobase::exprs(eset), "CsparseMatrix")
  is_a1 <- eset$celltype == "A1"
  p_values <- function(test) {
    result <- quietly(FindMarkers.proxy(
      values, eset$celltype, "A1", c("A2", "A3", "B1", "B2"),
      test.use.value = test, param.logfc.threshold = 0.1))
    setNames(result$p_val, rownames(result))
  }
  expected <- function(genes, test) {
    sapply(genes, function(gene) test(values[gene, is_a1], values[gene, !is_a1]))
  }

  found <- p_values("wilcox")
  expect_gt(length(found), 20)
  expect_equal(found, expected(names(found), function(x, y) {
    wilcox.test(x, y, exact = FALSE)$p.value
  }))
  found <- p_values("t")
  expect_equal(found, expected(names(found), function(x, y) t.test(x, y)$p.value))
  found <- p_values("poisson")
  expect_equal(found, expected(names(found), function(x, y) {
    model <- glm(c(x, y) ~ rep(1:2, c(length(x), length(y))), family = "poisson")
    summary(model)$coefficients[2, 4]
  }))
})

test_that("The names of the genes are not changed", {
  renamed <- Biobase::exprs(eset)
  rownames(renamed) <- sub("gene", "HLA_", rownames(renamed))
  rownames(profiles) <- rownames(renamed)
  renamed <- getESET(renamed, fdata = rownames(renamed), pdata = Biobase::pData(eset))
  markers <- quietly(calculate_markers(renamed, profiles, "celltype",
                                       verbose = FALSE))

  expect_equal(markers$total_markers,
               sub("gene", "HLA_", quietly(select_markers())$total_markers))
})

test_that("The genes without p-value are markers only with convert_inf_to_zero", {
  # bimod has no p-value if all the values that are not zero are the same
  counts <- Biobase::exprs(eset)
  counts["gene1", ] <- as.numeric(eset$celltype == "A1")
  same_value <- getESET(counts, fdata = rownames(counts), pdata = Biobase::pData(eset))
  markers <- function(marker_strategy) {
    quietly(select_markers(same_value, test.use.value = "bimod",
                           param.logfc.threshold = 0.5,
                           marker_strategy = marker_strategy))$total_markers
  }

  expect_false("gene1" %in% markers("keep_default_values"))
  expect_true("gene1" %in% markers("convert_inf_to_zero"))
})
