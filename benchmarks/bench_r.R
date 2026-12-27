# Time DecoFlexR: folder, name, repeats and threads (not used).
suppressMessages(library(DecoFlex))

arguments <- commandArgs(trailingOnly = TRUE)
folder <- arguments[1]
output <- file.path(folder, arguments[2])
repeats <- as.integer(arguments[3])

counts <- as(Matrix::readMM(file.path(folder, "counts.mtx")), "CsparseMatrix")
pdata <- read.delim(file.path(folder, "cells.tsv"), row.names = 1)
genes <- readLines(file.path(folder, "genes.txt"))
dimnames(counts) <- list(genes, rownames(pdata))
cells <- getESET(counts, fdata = data.frame(gene = genes), pdata = pdata)
bulk <- as.matrix(read.delim(file.path(folder, "bulk.tsv"), row.names = 1))

groups <- regmatches(tree <- readLines(file.path(folder, "tree.txt")),
                     gregexpr("[^(),]+(,[^(),]+)*", tree))[[1]]
groups <- strsplit(groups[nchar(groups) > 0], ",")
hierarchy <- list(tree_level = 0, leaf_number = 1, celltype_list = unlist(groups),
                  next_level_clustering = lapply(seq_along(groups), function(i) {
                    list(tree_level = 1, leaf_number = i, celltype_list = groups[[i]],
                         next_level_clustering = NULL)
                  }))

seconds <- list()
measure <- function(step, work) {
  times <- NULL
  for (i in seq_len(repeats)) {
    start <- proc.time()[["elapsed"]]
    result <- work()
    times <- c(times, proc.time()[["elapsed"]] - start)
  }
  seconds[[step]] <<- times
  result
}
deconvolve <- function(others) {
  run_deconvolution_tree_guided_recursive(
    bulk_data = bulk, single_cell_data_exp = cells, sub_clusters_var = "type",
    sample = "sample", hierarchy = hierarchy, param.logfc.threshold = 0.5,
    include_other_branches = others)
}
# The first use of Python and Seurat in a session is slower.
reticulate::import("NMMFlex.factorization")
suppressMessages(loadNamespace("Seurat"))

tree <- measure("tree", function() deconvolve(FALSE))
others <- measure("others", function() deconvolve(TRUE))
found <- measure("discover", function() {
  calculate_best_cluster_global(cells, var_cell_type = "type", var_sample = "sample",
                                param.logfc.threshold = 0.5)
})

tree_text <- function(node) {
  if (length(node$celltype_list) == 1) return(node$celltype_list)
  parts <- node$celltype_list
  if (!is.null(node$next_level_clustering)) {
    parts <- sapply(node$next_level_clustering, tree_text)
  }
  paste0("(", paste(parts, collapse = ","), ")")
}
for (step in c("tree", "others")) {
  proportions <- get(step)$back_propagation_proportions_top_detailed
  write.table(proportions, paste0(output, ".", step, ".tsv"), sep = "\t",
              quote = FALSE, col.names = NA)
}
writeLines(jsonlite::toJSON(list(
  seconds = seconds, discovered = jsonlite::unbox(tree_text(found$tree_result[["1"]])),
  markers = tree$markers.top.clusters.object$total_markers), digits = NA),
  paste0(output, ".json"))
