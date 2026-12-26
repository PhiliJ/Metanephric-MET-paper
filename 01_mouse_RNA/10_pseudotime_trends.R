# Figure S1. Fit expression and inferred activity on the same saved RNA clock.
library(qs)
library(mgcv)
library(ggplot2)
library(data.table)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

p <- qread(file.path(project, "work/Figure_20261115/plot_payload.qs"))
md <- p$core$metadata
rna <- p$core$expression
activity <- p$VIPER$ARACNe_metaVIPER
stopifnot(identical(colnames(rna), md$cell), identical(colnames(activity), md$cell))
ggplot(md, aes(pseudotime, analysis_celltype, colour = analysis_celltype)) + geom_jitter(width = 0,
  height = 0.18, size = 0.25) + stat_summary(fun = median, geom = "point", colour = "black", orientation = "y") +
  labs(x = "Pseudotime", y = NULL) + theme_classic() + guides(colour = "none")

genes <- c("Six2", "Cited1", "Eya1", "Wnt4", "Pax8", "Hnf1b", "Epcam", "Ocln", "Hnf4a", "Wt1")
regulators <- c("Six2", "Zeb1", "Lef1", "Pax8", "Lhx1", "Hnf1b")
for (readout in c("RNA", "metaVIPER")) {
  values <- if (readout == "RNA")
    rna[genes, ] else activity[regulators, ]
  # Use a log link for the nonnegative expression curves. Activity is signed.
  model_family <- if (readout == "RNA")
    quasipoisson(link = "log") else gaussian()
  observed <- list()
  curves <- list()
  for (gene in rownames(values)) {
    q <- data.frame(time = md$pseudotime, value = values[gene, ], state = md$analysis_celltype)
    fit <- gam(value ~ s(time, k = 7, bs = "cs"), data = q, method = "REML", family = model_family)
    pred <- data.frame(time = seq(min(q$time), max(q$time), length.out = 250))
    pred$value <- predict(fit, newdata = pred, type = "response")
    observed[[gene]] <- q
    curves[[gene]] <- pred
  }
  points <- rbindlist(observed, idcol = "gene")
  lines <- rbindlist(curves, idcol = "gene")
  plot <- ggplot(points, aes(time, value)) + geom_point(aes(colour = state), size = 0.2) + geom_line(data = lines,
    colour = if (readout == "RNA")
      "black" else "#3D6B98") + facet_wrap(~gene, scales = "free_y") + theme_classic() + labs(x = "Pseudotime",
    y = readout)
  print(plot)
}

# Plot the native activity scores on the same core embedding and in the same time bins.
xy <- p$core$UMAP
stopifnot(identical(rownames(xy), md$cell))
points <- data.frame(UMAP1 = xy[, 1], UMAP2 = xy[, 2], t(activity[regulators, ]))
points <- melt(as.data.table(points), id.vars = c("UMAP1", "UMAP2"), variable.name = "TF")
ggplot(points, aes(UMAP1, UMAP2, colour = value)) + geom_point(size = 0.3) + facet_wrap(~TF) + coord_equal() +
  theme_void() + scale_colour_gradient2(low = "#3D6B98", high = "#C0203C", name = "metaVIPER")
bin <- cut(md$pseudotime, breaks = seq(min(md$pseudotime), max(md$pseudotime), length.out = 51), include.lowest = TRUE,
  labels = FALSE)
bin_mean <- sapply(1:50, function(k) rowMeans(activity[regulators, bin == k, drop = FALSE]))
pheatmap::pheatmap(bin_mean[, -c(31, 32)], cluster_rows = FALSE, cluster_cols = FALSE, gaps_col = 30,
  show_colnames = FALSE, main = "Inferred TF activity")
