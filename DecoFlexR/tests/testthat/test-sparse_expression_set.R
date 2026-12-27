set.seed(1)
counts <- matrix(rpois(50 * 40, 0.5), nrow = 50,
                 dimnames = list(paste0("gene", 1:50), paste0("cell", 1:40)))
# No empty genes, because create_basis_multiple drops them.
counts[, 1] <- 1
sparse_counts <- as(counts, "CsparseMatrix")
pdata <- data.frame(celltype = rep(c("A", "B"), 20),
                    subject = rep(c("s1", "s2"), each = 20),
                    condition = "control")
fdata <- data.frame(gene = rownames(counts))

test_that("getESET keeps the data sparse", {
  eset <- getESET(sparse_counts, fdata = fdata, pdata = pdata)

  expect_s4_class(eset, "ExpressionSet")
  expect_true(validObject(eset))
  expect_s4_class(Biobase::exprs(eset), "dgCMatrix")
  expect_identical(Biobase::exprs(eset), sparse_counts)
  expect_identical(Biobase::pData(eset)$celltype, pdata$celltype)
  expect_identical(Biobase::fData(eset)$gene, fdata$gene)
  expect_identical(Biobase::sampleNames(eset), colnames(counts))
  expect_identical(Biobase::featureNames(eset), rownames(counts))
})

test_that("getESET stores a dense matrix as sparse", {
  eset <- getESET(counts, fdata = fdata, pdata = pdata)

  expect_s4_class(Biobase::exprs(eset), "dgCMatrix")
  expect_equal(as.matrix(Biobase::exprs(eset)), counts)
})

test_that("Subsets of a sparse ExpressionSet stay sparse", {
  eset <- getESET(sparse_counts, fdata = fdata, pdata = pdata)
  subset_eset <- eset[1:10, eset$celltype == "A"]

  expect_s4_class(Biobase::exprs(subset_eset), "dgCMatrix")
  expect_equal(as.matrix(Biobase::exprs(subset_eset)),
               counts[1:10, pdata$celltype == "A"])
})

test_that("Pseudo bulk samples are the sums of the cells of each subject", {
  eset <- getESET(sparse_counts, fdata = fdata, pdata = pdata)
  result <- generateBulk_allcells(eset, ct.varname = "celltype",
                                  sample = "subject", disease = "condition")

  expect_equal(as.matrix(Biobase::exprs(result$pseudo_eset)),
               cbind(s1 = rowSums(counts[, 1:20]),
                     s2 = rowSums(counts[, 21:40])))
  expect_true(all(result$truep == 0.5))
})

test_that("The reference has one profile per cell type", {
  eset <- getESET(sparse_counts, fdata = fdata, pdata = pdata)
  basis <- create_basis_multiple(eset, ct.varname = "celltype",
                                 sample = "subject")$basis

  # Mean over subjects of the relative profile times the mean library size.
  expected <- sapply(c("A", "B"), function(celltype) {
    by_subject <- lapply(c("s1", "s2"), function(subject) {
      counts[, pdata$celltype == celltype & pdata$subject == subject]
    })
    profiles <- sapply(by_subject, function(y) rowSums(y) / sum(y))
    rowMeans(profiles) * mean(sapply(by_subject, function(y) sum(y) / ncol(y)))
  })
  expect_equal(basis, expected)
})
