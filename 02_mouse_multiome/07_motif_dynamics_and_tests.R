# Figures 2I–L and S2. All tests are descriptive comparisons within a single library.
library(qs)
library(data.table)
library(ggplot2)
library(pheatmap)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

run <- file.path(results, "98_E16_WNN_DIM5_Monocle2_chromVAR_20261105")
x <- qread(file.path(run, "inputs/selected_core_analysis_input.qs"))
clock <- fread(file.path(run, "Monocle2/all2222_native_pseudotime.csv"))
z <- x$chromVAR
stopifnot(identical(colnames(z), x$metadata$cell))
time <- clock$pseudotime[match(colnames(z), clock$cell)]
bin <- cut(time, seq(min(time), max(time), length.out = 51), labels = FALSE, include.lowest = TRUE)
avg <- sapply(1:50, function(b) rowMeans(z[, bin == b, drop = FALSE]))
# Standardize the 50 bin means for each motif. Keep the native scores for the tests.
dynamics <- t(scale(t(avg)))
models <- c("MA0079.5", "MA0746.3", "MA0488.2", "MA1140.3", "MA1951.2", "MA1127.1", "MA1119.2", "MA2094.1",
  "MA0153.2")
# The heatmap includes six additional models beyond the nine tested below.
heatmap_models <- c("MA0079.5", "MA0746.3", "MA0488.2", "MA1140.3", "MA1951.2", "MA0477.3", "MA0478.2",
  "MA1136.1", "MA1127.1", "MA1134.2", "MA1129.1", "MA1119.2", "MA2094.1", "MA1518.3", "MA0153.2")
pheatmap(dynamics[heatmap_models, ], cluster_rows = FALSE, cluster_cols = FALSE, show_colnames = FALSE,
  main = "chromVAR along RNA pseudotime")
state <- factor(x$metadata$core_celltype, levels = c("NPC", "PTA", "RV"))
tests <- list()
for (id in models) {
  for (pair in list(c("PTA", "NPC"), c("RV", "PTA"), c("RV", "NPC"))) {
    a <- z[id, state == pair[1]]
    b <- z[id, state == pair[2]]
    test <- wilcox.test(a, b, alternative = "two.sided", exact = FALSE, correct = TRUE)
    tests[[length(tests) + 1]] <- data.table(motif = id, comparison = paste(pair, collapse = " vs "),
      delta_mean = mean(a) - mean(b), U = unname(test$statistic), p = test$p.value)
  }
}
stats <- rbindlist(tests)
stats[, q := p.adjust(p, method = "BH")]
stopifnot(nrow(stats) == 27)
print(stats)
long <- data.table(state = rep(state, length(models)), motif = rep(models, each = ncol(z)), deviation = as.vector(t(z[models,
  ])))
# Map the same nuclei and native deviation scores onto the fixed DIM5 WNN embedding.
stopifnot(identical(rownames(x$UMAP), colnames(z)))
long[, umap1 := rep(x$UMAP[, 1], length(models))]
long[, umap2 := rep(x$UMAP[, 2], length(models))]
ggplot(long, aes(umap1, umap2, colour = deviation)) + geom_point(size = 0.3) + scale_colour_gradient2(low = "#3D6B98",
  high = "#C0203C") + facet_wrap(~motif) + coord_equal() + theme_void()

ggplot(long, aes(state, deviation, fill = state)) + geom_violin(trim = TRUE) + geom_jitter(width = 0.12,
  size = 0.15, alpha = 0.4) + geom_boxplot(width = 0.16, outlier.shape = NA) + facet_wrap(~motif,
  scales = "free_y") + labs(x = NULL, y = "chromVAR deviation (z)") + theme_classic()

cuts <- fread(file.path(results, "105_Figure/Fig2/G_native_HINT_focus_profile_values.csv"))
ggplot(cuts[motif %in% models], aes(position_bp, native_normalized_cuts, colour = celltype)) + geom_line() +
  facet_wrap(~model, scales = "free_y") + labs(x = "Distance from motif centre (bp)", y = "Normalized HINT cleavage") +
  theme_classic()
