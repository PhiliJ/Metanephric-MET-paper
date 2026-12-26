# Mouse transcription factor activity. Use the same gene-wise signature in every cell block.
library(qs)
library(viper)
library(matrixStats)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

run <- file.path(results, "91_new_alltime_core_program_20261104")
x <- qread(file.path(run, "inputs/scoring/shared_RNA_scoring_input.qs"))
params <- qread(file.path(run, "inputs/scoring/global_gene_z_parameters.qs"))
# Use the archived whole-cohort mean and sample SD to avoid a second large dense copy.
genes <- rownames(x$data)[params$variable]
networks <- qread(file.path(run, "TF_activity/ARACNe_metaVIPER/native_primary_top50_regulons.qs"))
networks <- networks[lengths(networks) > 0]
data("dorothea_mm", package = "dorothea")
net <- subset(dorothea_mm, confidence %in% c("A", "B") & target %in% genes & is.finite(mor) & mor !=
  0)
reg <- list()
for (tf in unique(net$tf)) {
  a <- net[net$tf == tf, ]
  a <- a[!duplicated(a$target), ]
  reg[[tf]] <- list(tfmode = setNames(a$mor, a$target), likelihood = setNames(rep(1, nrow(a)), a$target))
}
blocks <- split(seq_len(ncol(x$data)), ceiling(seq_len(ncol(x$data))/500))
direct <- list()
meta <- list()
for (i in seq_along(blocks)) {
  d <- as.matrix(x$data[genes, blocks[[i]], drop = FALSE])
  z <- (d - params$mean[params$variable])/params$sd[params$variable]
  direct[[i]] <- viper::viper(z, reg, method = "none", minsize = 5, eset.filter = FALSE, pleiotropy = TRUE,
    cores = 1)
  # This is the direct formulation of the multi-network calculation.  The production run cached
  # repeated target intersections for efficiency.
  meta[[i]] <- viper::viper(z, networks, method = "none", minsize = 50, eset.filter = FALSE, pleiotropy = TRUE,
    mvws = 1, cores = 1)
}
activity <- do.call(cbind, meta)
md <- x$metadata
stopifnot(identical(colnames(activity), md$cell))
selected <- intersect(c("Sp1", "Sp3", "Jun", "Fos", "Six2", "Pax8"), rownames(activity))
long <- data.frame(TF = rep(selected, each = nrow(md)), state = md$analysis_celltype, activity = as.vector(t(activity[selected,
  , drop = FALSE])))
ggplot(long, aes(state, activity, fill = state)) + geom_violin() + facet_wrap(~TF) + theme_classic() +
  labs(x = NULL, y = "Inferred metaVIPER activity")
