# Original fetal RNA score cohort. Scores were later joined to the revised states by nucleus ID.
library(qs)
library(Matrix)
library(edgeR)
library(GSVA)
library(BiocParallel)
project <- Sys.getenv("MET_ROOT", "../..")
human <- file.path(project, "outputs", "human_MET_night_20261025")
run <- file.path(human, "14_fetal_new_core_downstream_20261028")
input <- file.path(run, "02_fetal_MET/core_counts_and_logNorm.qs")

x <- qread(input)
md <- x$metadata
mat <- x$data
cnt <- x$counts
universe <- rownames(cnt)[Matrix::rowSums(cnt) > 0]
mat <- mat[universe, ]
gmt <- file.path(project, "work/human_MET_night_20261025/resources/human_ZGZ_exact.gmt")
lines <- strsplit(readLines(gmt), "\t", fixed = TRUE)
sets <- setNames(lapply(lines, function(z) unique(z[-c(1, 2)])), vapply(lines, `[`, character(1), 1))
stopifnot(!anyDuplicated(names(sets)))
mapped <- lapply(sets, intersect, y = universe)
n <- lengths(mapped)
coverage <- data.frame(term = names(sets), original_genes = lengths(sets), measured_genes = n, eligible = n >=
  10 & n <= 500, reason = ifelse(n < 10, "fewer10_measured_genes", ifelse(n > 500, "over500_measured_genes",
  "eligible")))
sets <- mapped[coverage$eligible]
stopifnot(length(sets) > 1000)
ix <- split(seq_len(ncol(mat)), ceiling(seq_len(ncol(mat))/500))
raw <- matrix(NA_real_, length(sets), ncol(mat), dimnames = list(names(sets), colnames(mat)))
for (i in seq_along(ix)) {
  cells <- colnames(mat)[ix[[i]]]
  par <- ssgseaParam(as.matrix(mat[, ix[[i]], drop = FALSE]), sets, minSize = 10, maxSize = 500,
    alpha = 0.25, normalize = FALSE, checkNA = "yes", use = "all.obs")
  es <- gsva(par, verbose = FALSE, BPPARAM = SerialParam())
  stopifnot(all(is.finite(es)), identical(colnames(es), cells), setequal(rownames(es), names(sets)))
  raw[rownames(es), cells] <- es
}
scores <- raw/diff(range(raw))
# Library-blocked RNA model at the original analysis_group stage.  Keep the developmental groups
# separate from the later core_celltype annotation.
key <- paste(md$GSM, md$analysis_group, sep = "|")
levelskey <- unique(key)
H <- sparseMatrix(i = seq_along(key), j = match(key, levelskey), x = 1)
pb <- cnt %*% H
pm <- md[match(levelskey, key), c("GSM", "analysis_group")]
ok <- tabulate(match(key, levelskey)) >= 20
pm <- pm[ok, ]
pm$GSM <- factor(pm$GSM)
groups <- c("uninducedNPC", "cyclingNPC", "primedNPC", "inducedNPC_PTA", "cycling_inducedNPC", "cycling_epithelializing_candidate")
pm$analysis_group <- factor(pm$analysis_group, levels = groups)
design <- model.matrix(~0 + analysis_group + GSM, data = pm)
y <- DGEList(counts = as.matrix(pb[, ok]))
keep <- filterByExpr(y, design = design)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)

# Use the same library adjustment in all 15 pairwise contrasts.
de <- list()
for (pair in combn(groups, 2, simplify = FALSE)) {
  v <- numeric(ncol(design))
  v[match(paste0("analysis_group", pair), colnames(design))] <- c(-1, 1)
  qlf <- glmQLFTest(fit, contrast = v)
  de[[paste(rev(pair), collapse = "_vs_")]] <- topTags(qlf, n = Inf, sort.by = "none")$table
}
