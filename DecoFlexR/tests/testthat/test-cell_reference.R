simulated <- simulate_single_cells()
eset <- simulated$eset
reference <- function(x, ..., sample = "sample") {
  quietly(decoflex_build_cell_reference(x, ct.varname = "celltype",
                                        sample = sample, ...))$basis
}

test_that("A cell type missing from a sample keeps its size", {
  incomplete <- eset[, !(eset$celltype == "A1" & eset$sample == "s3")]

  for (type in c("basis", "basis.mvw")) {
    expect_equal(colSums(reference(incomplete, reference_type = type)),
                 colSums(reference(eset, reference_type = type)),
                 tolerance = 0.05)
  }
})

test_that("Cell types can be given as a factor", {
  with_factor <- eset
  with_factor$celltype <- factor(eset$celltype)
  selected <- c("B2", "A3", "B1")

  expect_equal(
    reference(with_factor,
              ct.sub = factor(selected, levels = levels(with_factor$celltype))),
    reference(eset, ct.sub = selected))
  expect_setequal(colnames(reference(with_factor)), unique(eset$celltype))
})

test_that("The reference can be built without samples", {
  one_sample <- eset
  one_sample$sample <- "s1"

  expect_equal(reference(eset, sample = NULL), reference(one_sample))
  expect_equal(quietly(decoflex_build_cell_reference(
    eset, ct.varname = "celltype", sample = NULL, verbose = TRUE))$basis,
    reference(one_sample))
})

test_that("The reference of one cell type is a matrix with one column", {
  one_sample <- eset[, eset$sample == "s1"]

  for (x in list(eset, one_sample)) {
    basis <- reference(x, ct.sub = "A1")
    expect_equal(ncol(basis), 1)
    expect_equal(colnames(basis), "A1")
    expect_true(all(rownames(basis) %in% rownames(eset)))
  }
})

test_that("True proportions follow the order of the pseudo bulk samples", {
  samples <- eset$sample
  samples[1:3] <- c("s3", "one_cell", "s1")
  eset$sample <- samples
  result <- generateBulk_allcells(eset, ct.varname = "celltype",
                                  sample = "sample")

  expect_equal(rownames(result$truep), colnames(result$pseudo_eset))
  expect_equal(unname(result$truep["one_cell", eset$celltype[2]]), 1)
  expect_equal(Biobase::exprs(result$pseudo_eset)[, "one_cell"],
               Biobase::exprs(eset)[, 2])
})

test_that("The true proportions of one sample are a matrix", {
  one_sample <- eset[, eset$sample == "s1"]
  truth <- generateBulk_allcells(one_sample, ct.varname = "celltype",
                                 sample = "sample")$truep

  expect_equal(dim(truth), c(1, 5))
  expect_equal(sum(truth), 1)
})
