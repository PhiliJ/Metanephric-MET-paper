# Single-cell gene set scores and the pseudotime heatmap in Figure 2.
library(qs)
library(GSVA)
library(BiocParallel)
library(pheatmap)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

run <- file.path(results, "91_new_alltime_core_program_20261104")
x <- qread(file.path(run, "inputs/analysis_input.qs"))
genes <- readLines(file.path(run, "inputs/scoring/shared_measured_gene_universe.txt"))
rna <- x$data[genes, ]
gmt <- strsplit(readLines(file.path(project, "work/MET.gmt")), "\t", fixed = TRUE)
sets <- setNames(lapply(gmt, function(s) intersect(s[-c(1, 2)], genes)), vapply(gmt, "[", "", 1))
sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 500]

# Score in blocks, then divide by a single range across all blocks and gene sets.
blocks <- split(seq_len(ncol(rna)), ceiling(seq_len(ncol(rna))/500))
es <- matrix(NA_real_, length(sets), ncol(rna), dimnames = list(names(sets), colnames(rna)))
for (idx in blocks) {
  param <- ssgseaParam(as.matrix(rna[, idx]), sets, minSize = 10, maxSize = 500, alpha = 0.25, normalize = FALSE)
  score <- gsva(param, BPPARAM = SerialParam())
  es[rownames(score), colnames(score)] <- score
}
es <- es/diff(range(es, na.rm = TRUE))
# Standardize each displayed pathway over the same 12,758 cells.
display_terms <- c("GOBP_MESENCHYMAL_TO_EPITHELIAL_TRANSITION_INVOLVED_IN_METANEPHROS_MORPHOGENESIS",
  "GOBP_ESTABLISHMENT_OF_EPITHELIAL_CELL_APICAL_BASAL_POLARITY", "GOBP_EPITHELIAL_CELL_CELL_ADHESION",
  "GOBP_TIGHT_JUNCTION_ASSEMBLY", "HALLMARK_NOTCH_SIGNALING")
pathway_z <- t(scale(t(es[display_terms, , drop = FALSE])))
term <- display_terms[1]
time <- qread(file.path(run, "trajectories/Monocle2/exact_native_time_and_source.qs"))$table
pseudotime <- time$pseudotime[match(colnames(rna), time$cell)]
stopifnot(all(is.finite(pseudotime)), identical(rownames(x$UMAP), colnames(rna)))
df <- data.frame(x = x$UMAP[, 1], y = x$UMAP[, 2], pseudotime = pseudotime, score = pathway_z[term,
  ])
ggplot(df, aes(x, y, colour = score)) + geom_point(size = 0.5) + coord_equal() + scale_colour_gradient2(low = "#3D6B98",
  high = "#C0203C", midpoint = 0) + theme_classic() + labs(x = "UMAP-1", y = "UMAP-2", colour = "ssGSEA (z)")

# Calculate all 50 bin means before hiding the two sparse bins in this display.
bin <- cut(pseudotime, breaks = seq(min(pseudotime), max(pseudotime), length.out = 51), include.lowest = TRUE,
  labels = FALSE)
stopifnot(identical(as.integer(table(factor(bin, levels = 1:50))[31:32]), c(2L, 0L)))
markers <- c("Six2", "Cited1", "Eya1", "Osr1", "Wnt4", "Pax8", "Lhx1", "Lef1", "Epcam", "Cdh1", "Ocln",
  "Hnf1b", "Jag1", "Vim", "Cdh2", "Snai1", "Snai2", "Zeb1", "Cdh6", "Hnf4a", "Wt1")
rna_mean <- sapply(1:50, function(b) Matrix::rowMeans(x$data[markers, bin == b, drop = FALSE]))
rna_z <- t(scale(t(rna_mean)))
path_mean <- sapply(1:50, function(b) rowMeans(pathway_z[, bin == b, drop = FALSE]))
# Pathways were standardized across cells, so they need no additional row scaling.
heat <- rbind(rna_z, path_mean[display_terms, , drop = FALSE])
pheatmap(heat[, -c(31, 32)], cluster_rows = FALSE, cluster_cols = FALSE, gaps_col = 30, show_colnames = FALSE,
  main = "Mouse MET pseudotime")
