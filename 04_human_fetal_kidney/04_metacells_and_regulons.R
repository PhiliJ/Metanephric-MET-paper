# Prepare separate ARACNe networks for the six eligible fetal RNA contexts.
library(qs)
library(Matrix)
library(RANN)
library(viper)
project <- Sys.getenv("MET_ROOT", "../..")
human <- file.path(project, "outputs", "human_MET_night_20261025")
run <- file.path(human, "14_fetal_new_core_downstream_20261028")
input <- file.path(run, "02_fetal_MET/core_counts_and_logNorm.qs")

set.seed(20261025)
tf <- unique(readLines(Sys.getenv("MET_HUMAN_TFS", "data/tfs-hugo.txt")))
x <- qread(input, nthreads = 1)
m <- x$metadata
cnt <- x$counts
pc <- x$PCA[, seq_len(min(20, ncol(x$PCA))), drop = FALSE]
stopifnot(identical(colnames(cnt), m$cell_id), identical(rownames(pc), m$cell_id))
# Balance anchor selection across libraries. All neighbours of an anchor share its GSM.
out <- file.path("results", "ARACNe")
eligibility <- list()
for (st in unique(m$network_context)) {
  all <- which(m$network_context == st)
  eligibility[[st]] <- data.frame(context = st, cells = length(all), eligible = length(all) >= 300)
  if (length(all) < 300)
    next
  libs <- sort(unique(m$GSM[all]))
  holdout <- character()
  if (length(libs) >= 3) {
    candidate <- sample(libs, max(1, floor(length(libs) * 0.2)))
    if (sum(!m$GSM[all] %in% candidate) >= 300)
      holdout <- candidate
  }
  train <- all[!m$GSM[all] %in% holdout]
  pools <- split(train, m$GSM[train])
  pools <- lapply(pools, function(v) v[sample.int(length(v))])
  anchors <- integer()
  k <- 1L
  repeat {
    for (p in pools) if (length(p) >= k) {
      anchors <- c(anchors, p[k])
      if (length(anchors) >= min(200, length(train)))
        break
    }
    if (length(anchors) >= min(200, length(train)))
      break
    k <- k + 1L
  }
  nn <- lapply(anchors, function(a) {
    local <- train[m$GSM[train] == m$GSM[a]]
    local[as.vector(RANN::nn2(pc[local, , drop = FALSE], query = pc[a, , drop = FALSE], k = min(10,
      length(local)))$nn.idx)]
  })
  H <- sparseMatrix(i = unlist(nn), j = rep(seq_along(nn), lengths(nn)), x = 1, dims = c(ncol(cnt),
    length(nn)))
  mc <- cnt %*% H
  depth <- colSums(mc)
  stopifnot(all(depth > 0))
  expr <- log1p(t(t(as.matrix(mc))/depth) * 10000)
  detect <- Matrix::rowMeans(cnt[, train, drop = FALSE] > 0) >= 0.01
  variable <- matrixStats::rowSds(expr) > 0
  expr <- expr[detect & variable, , drop = FALSE]
  colnames(expr) <- sprintf("MC%04d", seq_len(ncol(expr)))
  regs <- intersect(tf, rownames(expr))
  stopifnot(length(regs) >= 2, all(is.finite(expr)))
  netdir <- file.path(out, "networks", st)
  dir.create(netdir, recursive = TRUE, showWarnings = FALSE)
  ef <- file.path(netdir, "expression.tsv")
  write.table(data.frame(gene = rownames(expr), expr, check.names = FALSE), ef, sep = "\t", quote = FALSE,
    row.names = FALSE)
  writeLines(regs, file.path(netdir, "input.txt"))
}

# Resume from the six consolidated ARACNe networks produced with the command in script 05.  Each
# regulator must have at least 50 finite targets in the measured gene universe.
base <- file.path(run, "06_ARACNe_VIPER/fetal/networks")
rna <- x$data[Matrix::rowSums(cnt) > 0, ]
mat <- as.matrix(rna)
mu <- rowMeans(mat)
sigma <- matrixStats::rowSds(mat)
ok <- is.finite(sigma) & sigma > 0
genes <- rownames(mat)[ok]
nets <- list()
for (folder in list.dirs(base, recursive = FALSE)) {
  id <- basename(folder)
  net <- read.delim(file.path(folder, "consolidated/network.txt"))
  net <- net[net$Regulator %in% genes & net$Target %in% genes & is.finite(net$MI) & net$MI > 0, ]
  p <- tempfile(fileext = ".tsv")
  write.table(net[, c("Regulator", "Target", "MI")], p, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
  expr <- qread(file.path(folder, "metacell_expression.qs"))
  reg <- aracne2regulon(p, eset = expr, format = "3col", gene = FALSE)
  nets[[id]] <- list()
  for (factor in names(reg)) {
    a <- reg[[factor]]
    k <- which(names(a$tfmode) %in% genes & is.finite(a$tfmode) & is.finite(a$likelihood))
    if (length(k) < 50)
      next
    k <- k[order(a$likelihood[k], decreasing = TRUE)][1:50]
    nets[[id]][[factor]] <- list(tfmode = a$tfmode[k], likelihood = a$likelihood[k])
  }
}
nets <- nets[lengths(nets) > 0]

# Calculate signatures across the entire cohort before splitting the cells into batches.  The
# human analysis used pleiotropy = FALSE. Each column represents one nucleus.
blocks <- split(seq_len(ncol(mat)), ceiling(seq_len(ncol(mat))/125))
activity <- list()
for (i in seq_along(blocks)) {
  signature <- (mat[ok, blocks[[i]], drop = FALSE] - mu[ok])/sigma[ok]
  activity[[i]] <- viper::viper(signature, regulon = nets, method = "none", nes = TRUE, pleiotropy = FALSE,
    bootstraps = 0, minsize = 50, eset.filter = FALSE, mvws = 1, cores = 1)
}
metaVIPER <- do.call(cbind, activity)
