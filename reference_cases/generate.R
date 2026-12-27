# Writes a small simulated dataset and the answers of DecoFlexR to it. The
# Python, Go and Rust versions must reproduce these answers. Run this again,
# from this folder, after a change that is meant to alter the results of R:
#
#   Rscript generate.R
#
# With --check it writes nothing, and fails if the answers of R are not the ones of
# cases.txt anymore.
#
# Data: counts.mtx (genes x cells), genes.txt, cells.tsv and bulk.tsv.
# Answers: cases.txt, with one record per line and its fields separated by tabs.
#   size, basis      reference of the cell types: cell sizes and profiles. The
#                    ones of own_sizes use other cell sizes
#   test             test of one gene, for one cell type against the rest: p-value,
#                    log2 fold change and adjusted p-value
#   discovery        tree found from the data
#   cluster          clustering of the first 30 cells with a distance and a method,
#                    cut in 4 and in 10 groups
#   bulk, truth      pseudo bulk of the cells and its true proportions
#   mix, metric      true proportions of the bulk, and accuracy of the `others`
#                    case rounded to 3 digits
#   condition        p-value of the t-test between the true proportions of the
#                    first two samples of the bulk and the other three
#   case             name, tree and options of a deconvolution, followed by its
#                    group (ordered markers of a group), markers (final ones of
#                    the level), level (proportions inside the level) and
#                    proportions records. Levels are named by their position in
#                    the tree: 0 is the root and 0.2 its second branch.

suppressMessages(library(DecoFlex))
check <- "--check" %in% commandArgs(trailingOnly = TRUE)

set.seed(2024)
celltypes <- c("A1", "A2", "A3", "B1", "B2", "C1")
outside <- "X1" # a cell type of the data that is not in the trees
all_types <- c(celltypes, outside)

# 1. Data ---------------------------------------------------------------------
# Every type has genes of its own, every group shares some, and A1 and B1 share
# others, which are the markers that delete_shared_level_markers removes.
own <- rep(all_types, each = 7)
group <- rep(c("A", "B"), each = 6)
crossed <- rep("A1B1", 6)
genes <- paste0("g", seq_len(length(own) + length(group) + length(crossed) + 30))
profiles <- matrix(rgamma(length(genes) * length(all_types), 0.6, 0.8),
                   nrow = length(genes), dimnames = list(genes, all_types))
level <- c(rep(c(16, 13, 11, 9, 7, 6, 5), length(all_types)), rep(8, 12), rep(9, 6))
for (type in all_types) {
  high <- c(own == type, group == substr(type, 1, 1),
            rep(type %in% c("A1", "B1"), 6), rep(FALSE, 30))
  profiles[high, type] <- level[high[seq_along(level)]]
}
profiles[length(genes), ] <- 0 # a gene that is never expressed

n_cells <- 230
type <- sample(all_types, n_cells, replace = TRUE)
sample_name <- sample(c("s1", "s2", "s3"), n_cells, replace = TRUE)
sample_name[type == "B2" & sample_name == "s3"] <- "s1" # missing from s3
size <- rgamma(n_cells, 12, 12)
counts <- matrix(rnbinom(length(genes) * n_cells, size = 4,
                         mu = sweep(profiles[, type], 2, size, "*")),
                 nrow = length(genes),
                 dimnames = list(genes, paste0("cell", seq_len(n_cells))))

mix <- matrix(rgamma(length(celltypes) * 5, 1.2), nrow = length(celltypes))
mix <- sweep(mix, 2, colSums(mix), "/")
bulk <- matrix(rpois(length(genes) * 5, 200 * profiles[, celltypes] %*% mix),
               nrow = length(genes),
               dimnames = list(genes, paste0("bulk", 1:5)))
# The gene names of both do not match completely, and have another order.
bulk <- bulk[sample(setdiff(genes, c("g3", "g50"))), ]
rownames(bulk)[1] <- "only_in_bulk"

if (!check) {
  entries <- which(counts > 0, arr.ind = TRUE)
  writeLines(c("%%MatrixMarket matrix coordinate integer general",
               paste(nrow(counts), ncol(counts), nrow(entries)),
               paste(entries[, 1], entries[, 2], counts[entries])), "counts.mtx")
  writeLines(genes, "genes.txt")
  write_table <- function(x, file) {
    write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  write_table(data.frame(cell = colnames(counts), type = type,
                         sample = sample_name), "cells.tsv")
  write_table(data.frame(gene = rownames(bulk), bulk), "bulk.tsv")
}

# 2. Answers ------------------------------------------------------------------
output <- NULL
number <- function(x) paste(formatC(as.numeric(x), digits = 12, format = "g",
                                    width = 1), collapse = " ")
record <- function(...) output <<- c(output, paste(..., sep = "\t"))
quietly <- function(code) {
  capture.output(result <- suppressWarnings(suppressMessages(code)))
  result
}

single_cell <- getESET(counts, fdata = data.frame(gene = genes),
                       pdata = data.frame(type = type, sample = sample_name,
                                          one_sample = "all"))

for (sample_var in c("sample", "one_sample")) {
  reference <- quietly(decoflex_build_cell_reference(
    single_cell, ct.sub = celltypes, ct.varname = "type",
    sample = sample_var))$detailed
  record("size", sample_var, number(reference$sum.mat))
  for (kind in c("basis", "basis.mvw")) {
    for (gene in rownames(reference[[kind]])) {
      record("basis", sample_var, kind, gene, number(reference[[kind]][gene, ]))
    }
  }
}

own_sizes <- setNames(c(500, 100, 300, 200, 400, 600), celltypes)
reference <- quietly(decoflex_build_cell_reference(
  single_cell, ct.sub = celltypes, ct.varname = "type", sample = "sample",
  ct.cell.size = own_sizes))$detailed
record("size", "own_sizes", number(reference$sum.mat))
for (gene in rownames(reference$basis.mvw)) {
  record("basis", "own_sizes", "basis.mvw", gene,
         number(reference$basis.mvw[gene, ]))
}

in_tree <- single_cell[, single_cell$type %in% celltypes]
values <- as(Biobase::exprs(in_tree), "CsparseMatrix")
for (test in c("wilcox", "bimod", "t", "negbinom", "poisson", "LR")) {
  for (one in c("A1", "C1")) {
    found <- quietly(DecoFlex:::FindMarkers.proxy(
      values, in_tree$type, one, setdiff(celltypes, one), test.use.value = test,
      param.logfc.threshold = 0.25))
    for (gene in rownames(found)) {
      record("test", test, one, gene,
             number(found[gene, c("p_val", "avg_log2FC", "p_val_adj")]))
    }
  }
}

# Trees are written as nested parentheses.
tree_text <- function(node) {
  if (is.null(node$next_level_clustering)) {
    return(paste0("(", paste(node$celltype_list, collapse = ","), ")"))
  }
  children <- sapply(node$next_level_clustering, function(child) {
    if (length(child$celltype_list) == 1) child$celltype_list else tree_text(child)
  })
  paste0("(", paste(children, collapse = ","), ")")
}
leaf_number <- 0
group_names <- NULL # name in R of every group, to the cell types it has
tree_node <- function(children, level = 0) {
  leaf_number <<- leaf_number + 1
  group_names[paste0("subcluster_level_", level, "_leaf_", leaf_number)] <<-
    paste(unlist(children), collapse = "+")
  node <- list(tree_level = level, leaf_number = leaf_number,
               celltype_list = unlist(children), next_level_clustering = NULL)
  if (any(lengths(children) > 1) || is.list(children)) {
    node$next_level_clustering <- lapply(children, tree_node, level = level + 1)
  }
  node
}

for (k in 2:3) {
  found <- quietly(calculate_best_cluster_global(
    in_tree, var_cell_type = "type", var_sample = "sample",
    max_k_tried_hier_clustering = k, param.logfc.threshold = 1))
  root <- found$tree_result[["1"]]
  record("discovery", k, tree_text(root), number(root$optimum$value_joint_cor))
}

similarity <- cor(counts[, 1:30])
for (distance in c("euclidean", "maximum", "manhattan", "canberra")) {
  for (method in c("average", "complete", "single", "mcquitty", "ward.D",
                   "ward.D2", "centroid", "median")) {
    merges <- hclust(dist(similarity, distance), method)
    for (k in c(4, 10)) {
      record("cluster", distance, method, k, number(cutree(merges, k)))
    }
  }
}

pseudo <- quietly(generateBulk_allcells(single_cell, "type", "sample"))
mixture <- as.matrix(Biobase::exprs(pseudo$pseudo_eset))
for (gene in genes) record("bulk", gene, number(mixture[gene, c("s1", "s2", "s3")]))
for (one in all_types) {
  record("truth", one, number(pseudo$truep[c("s1", "s2", "s3"), one]))
}

one_level <- celltypes
two_levels <- list(c("A1", "A2", "A3"), c("B1", "B2"), "C1")
three_levels <- list(list(c("A1", "A2"), "A3"), c("B1", "B2", "C1"))
big_group <- list(c("A1", "A2", "A3", "B1", "B2"), "C1")
cases <- list(
  list("one_level", one_level, list()),
  list("one_level_basis", one_level, list(reference_type = "basis")),
  list("tree", two_levels, list()),
  list("one_sample", two_levels, list(sample = "one_sample")),
  list("others", two_levels, list(include_other_branches = TRUE)),
  list("others_basis", two_levels,
       list(include_other_branches = TRUE, reference_type = "basis")),
  list("three_levels", three_levels, list(include_other_branches = TRUE)),
  list("just_top", two_levels, list(deconvolute_just_top = TRUE)),
  list("shared_level", two_levels, list(delete_shared_level_markers = TRUE)),
  list("shared_internal", two_levels,
       list(delete_shared_internal_markers = TRUE)),
  list("global", two_levels, list(use_global_makers = TRUE)),
  list("global_shared", two_levels,
       list(use_global_makers = TRUE, delete_shared_level_markers = TRUE)),
  list("all_markers", two_levels, list(use_min_cor_strategy = FALSE)),
  list("percentile", two_levels,
       list(use_min_cor_strategy = FALSE, percentile_markers = 0.5)),
  list("percentile_min_corr", two_levels,
       list(percentile_markers.min_corr = 0.25)),
  list("few_markers", two_levels,
       list(minimum_markers = 2, min_delta_cor_threshold = 0.01)),
  list("fold_change_order", two_levels,
       list(ordering_strategy = "foldchange_pvalue")),
  list("filter", two_levels, list(filter_markers = c("g1", "g2", "g22"))),
  list("test_bimod", two_levels, list(test.use.value = "bimod")),
  list("test_t", two_levels, list(test.use.value = "t")),
  list("test_negbinom", two_levels, list(test.use.value = "negbinom")),
  list("test_poisson", two_levels, list(test.use.value = "poisson")),
  list("test_LR", two_levels, list(test.use.value = "LR")),
  list("big_group", big_group, list()),
  list("threshold_cut", big_group, list(marker_strategy = "threshold_cut"))
)

group_name <- function(name) {
  if (name %in% names(group_names)) group_names[[name]] else name
}
record_level <- function(result, path) {
  top <- result$result_deco_top_cluster
  if (is.null(top)) return(invisible())
  markers <- result$markers.top.clusters.object
  for (name in names(markers$list_markers)) {
    if (!is.null(markers$list_markers[[name]]$gene_name)) {
      record("group", path, group_name(name),
             paste(rownames(markers$list_markers[[name]]), collapse = " "))
    }
  }
  record("markers", path, paste(markers$total_markers, collapse = " "))
  for (name in rownames(top$h)) {
    record("level", path, group_name(name), number(top$h[name, ]))
  }
  for (i in seq_along(result$deco_results_list)) {
    record_level(result$deco_results_list[[i]], paste0(path, ".", i))
  }
}

for (case in cases) {
  leaf_number <- 0
  tree <- tree_node(case[[2]])
  options <- case[[3]]
  text <- paste(names(options), sapply(options, paste, collapse = ","),
                sep = "=", collapse = " ")
  record("case", case[[1]], tree_text(tree), if (length(options)) text else "")
  arguments <- modifyList(list(sample = "sample", param.logfc.threshold = 1),
                          options)
  result <- quietly(do.call(run_deconvolution_tree_guided_recursive, c(
    list(bulk_data = bulk, single_cell_data_exp = in_tree,
         sub_clusters_var = "type", hierarchy = tree,
         delta_threshold = 1e-12, max_iterations = 50000), arguments)))
  record_level(result, "0")
  proportions <- result$back_propagation_proportions_top_detailed
  for (name in rownames(proportions)) {
    record("proportions", name, number(proportions[name, ]))
  }
  if (case[[1]] == "others") {
    rounded <- round(as.matrix(proportions)[celltypes, ], 3)
    dimnames(mix) <- dimnames(rounded)
    metrics <- calculate_performance_metrics(mix, rounded)
    for (one in celltypes) record("mix", one, number(mix[one, ]))
    record("metric", "RMSD", number(metrics$RMSD))
    record("metric", "mAD", number(metrics$mAD))
    record("metric", "Pearson", number(metrics$Pearson))
    record("metric", "RMSD_by_sample", number(metrics$RMSD_by_sample))
    record("metric", "mAD_by_sample", number(metrics$mAD_by_sample))
    record("metric", "Pearson_by_sample", number(metrics$Pearson_by_sample))
  }
}

for (one in celltypes) {
  record("condition", one, number(t.test(mix[one, 1:2], mix[one, 3:5])$p.value))
}

# 3. Write them, or compare them with the ones of the file ---------------------
if (!check) {
  writeLines(output, "cases.txt")
} else {
  fields <- function(lines) unlist(strsplit(lines, "[\t ]"))
  expected <- fields(readLines("cases.txt"))
  found <- fields(output)
  if (length(found) != length(expected)) {
    stop("R has ", length(found), " values and cases.txt ", length(expected))
  }
  numbers <- suppressWarnings(cbind(as.numeric(found), as.numeric(expected)))
  same <- found == expected |
    (!is.na(rowSums(numbers)) &
       abs(numbers[, 1] - numbers[, 2]) <= 1e-6 * pmax(abs(numbers[, 2]), 1e-3))
  if (!all(same)) {
    first <- which(!same)[1]
    stop(sum(!same), " values of R are not the ones of cases.txt. The first one is ",
         found[first], " instead of ", expected[first])
  }
  message("The ", length(found), " values are the ones of cases.txt")
}
