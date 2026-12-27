skip_without_nmmflex <- function() {
  skip_if_not(reticulate::py_module_available("NMMFlex"),
              "NMMFlex is not installed")
}

quietly <- function(code) {
  capture.output(result <- suppressMessages(code))
  result
}

# Counts of single cells. Each cell type has 20 genes of its own, and the types
# with the same first letter share another 20.
simulate_single_cells <- function(celltypes = c("A1", "A2", "A3", "B1", "B2"),
                                  n_cells = 300, samples = paste0("s", 1:3),
                                  sample_var = "sample") {
  set.seed(1)
  groups <- substr(celltypes, 1, 1)
  own <- rep(celltypes, each = 20)
  shared <- rep(unique(groups), each = 20)
  n_genes <- length(own) + length(shared) + 40
  profiles <- matrix(rgamma(n_genes * length(celltypes), 2, 2), nrow = n_genes,
                     dimnames = list(paste0("gene", seq_len(n_genes)),
                                     celltypes))
  for (i in seq_along(celltypes)) {
    profiles[c(own == celltypes[i], shared == groups[i], rep(FALSE, 40)), i] <-
      25
  }

  celltype <- rep(celltypes, length.out = n_cells)
  counts <- matrix(rpois(n_genes * n_cells, profiles[, celltype]),
                   nrow = n_genes,
                   dimnames = list(rownames(profiles),
                                   paste0("cell", seq_len(n_cells))))
  pdata <- data.frame(group = substr(celltype, 1, 1), celltype = celltype)
  pdata[[sample_var]] <- sample(samples, n_cells, replace = TRUE)
  list(eset = getESET(counts, fdata = rownames(counts), pdata = pdata),
       profiles = profiles)
}

# Bulk samples with known proportions.
simulate_bulk <- function(profiles, samples = paste0("bulk", 1:6)) {
  set.seed(2)
  proportions <- matrix(rgamma(ncol(profiles) * length(samples), 1),
                        nrow = ncol(profiles),
                        dimnames = list(colnames(profiles), samples))
  proportions <- sweep(proportions, 2, colSums(proportions), "/")
  list(bulk = profiles %*% proportions, proportions = proportions)
}

node <- function(level, leaf, celltype_list, children = NULL) {
  list(tree_level = level, leaf_number = leaf, celltype_list = celltype_list,
       next_level_clustering = children)
}

mean_error <- function(estimated, truth) {
  mean(abs(as.matrix(estimated)[rownames(truth), colnames(truth)] - truth))
}
