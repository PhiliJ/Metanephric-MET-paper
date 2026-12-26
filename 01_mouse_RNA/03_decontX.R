# Estimate ambient RNA within each sample or barcode partition.
library(qs)
library(Matrix)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

qc <- file.path(results, "73_core_doublet_decontam_RAPIDS_20261103")
x <- qread(file.path(qc, "inputs/all47526_raw_counts_exact.qs"))
md <- read.csv(file.path(qc, "all47526_doublet_metadata.csv"), check.names = FALSE)
stopifnot(identical(colnames(x), md$cell))
keep <- !as.logical(md$exclude_doublet)
units <- sort(unique(md$processing_unit))
corrected <- vector("list", length(units))
md$contamination <- NA_real_

for (i in seq_along(units)) {
  ix <- which(md$processing_unit == units[i] & keep)
  m <- x[, ix, drop = FALSE]
  types <- table(md$celltype[ix])
  # Retain original counts when the broad cell type reference is too small.
  corrected[[i]] <- m
  if (length(ix) < 100 || sum(types >= 10) < 2)
    next
  fit <- decontX::decontX(m, z = as.integer(factor(md$celltype[ix])), seed = 20261103 + i - 1L)
  corrected[[i]] <- as(fit$decontXcounts, "dgCMatrix")
  md$contamination[ix] <- fit$contamination
}

analysis_counts <- do.call(cbind, corrected)
analysis_counts <- analysis_counts[, md$cell[keep]]
md <- md[keep, ]
# A nonzero fractional residual below one is not counted as a detected gene.
md$genes_ge1 <- Matrix::colSums(analysis_counts >= 1)
ggplot(md, aes(genes_ge1, fill = study)) + geom_histogram(bins = 70) + geom_vline(xintercept = 200,
  linetype = 2) + facet_wrap(~study, scales = "free_y") + labs(x = "Genes with corrected count ≥ 1",
  y = "Cells") + theme_classic() + guides(fill = "none")
use <- md$genes_ge1 >= 200
analysis_counts <- analysis_counts[, use]
raw_counts <- x[, colnames(analysis_counts)]
stopifnot(identical(dimnames(analysis_counts), dimnames(raw_counts)), sum(use) == 46209)
