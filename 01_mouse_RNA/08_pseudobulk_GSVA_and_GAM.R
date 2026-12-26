# Figures 2D and S3. One observation is a library profile, not an individual cell.
library(qs)
library(Matrix)
library(edgeR)
library(GSVA)
library(data.table)
library(mgcv)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

run <- file.path(results, "91_new_alltime_core_program_20261104")
x <- qread(file.path(run, "inputs/scoring/shared_RNA_scoring_input.qs"))
m <- x$metadata
gmt <- strsplit(readLines(file.path(project, "work/MET.gmt")), "\t", fixed = TRUE)
scores <- list()
for (scope in c("whole", "state")) {
  group <- paste(m$library_id, m$age, sep = "|")
  if (scope == "state")
    group <- paste(group, m$analysis_state, sep = "|")
  key <- unique(group)
  idx <- match(group, key)
  sums <- x$counts %*% sparseMatrix(i = seq_along(idx), j = idx, x = 1)
  colnames(sums) <- key
  md <- m[match(key, group), c("study", "library_id", "age_num", "analysis_state")]
  md$cells <- tabulate(idx, nbins = length(key))
  keep <- md$cells >= 10 & Matrix::colSums(sums) >= 1000
  md <- md[keep, ]
  if (scope == "whole")
    md$analysis_state <- "Whole core"
  # Compute TMM and GSVA separately for the two profile sets.
  y <- DGEList(as.matrix(sums[, keep]))
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE, prior.count = 1)
  active <- rowSums(y$counts) > 0 & apply(logcpm, 1, sd) > 0
  logcpm <- logcpm[active, ]
  sets <- setNames(lapply(gmt, function(s) intersect(s[-c(1, 2)], rownames(logcpm))), vapply(gmt,
    "[", "", 1))
  sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 500]
  par <- gsvaParam(logcpm, sets, minSize = 10, maxSize = 500, kcdf = "Gaussian", tau = 1, maxDiff = TRUE,
    absRanking = FALSE)
  scores[[scope]] <- list(metadata = md, score = gsva(par, BPPARAM = BiocParallel::SerialParam()))
}
stopifnot(ncol(scores$whole$score) == 85, ncol(scores$state$score) == 159)

# This panel uses equally weighted libraries. Fit native scores and standardize only the age
# means.
selected <- c("GOBP_MESENCHYMAL_TO_EPITHELIAL_TRANSITION", "GOBP_MESENCHYMAL_TO_EPITHELIAL_TRANSITION_INVOLVED_IN_METANEPHROS_MORPHOGENESIS",
  "GOBP_RENAL_VESICLE_DEVELOPMENT", "GOBP_EPITHELIAL_CELL_CELL_ADHESION", "HALLMARK_APICAL_JUNCTION",
  "GOBP_EPITHELIAL_CELL_DIFFERENTIATION_INVOLVED_IN_KIDNEY_DEVELOPMENT", "GOBP_ADHERENS_JUNCTION_ASSEMBLY",
  "GOBP_METANEPHRIC_RENAL_VESICLE_MORPHOGENESIS", "GOBP_CANONICAL_WNT_SIGNALING_PATHWAY", "HALLMARK_TGF_BETA_SIGNALING")
# The study fit all 23 pathways in catalogue order, then selected ten for display.
catalogue <- fread(file.path(results, "105_Figure/Fig1/J04_pathway_age_trend_catalog.csv"))
stopifnot(nrow(catalogue) == 23, all(selected %in% catalogue$term))
set.seed(471023)
knots <- list()
curves <- list()
for (term in catalogue$term) {
  z <- scores$whole$metadata
  z$score <- scores$whole$score[term, ]
  # Scan for a change in slope away from the endpoints of the age range.
  age <- z$age_num
  observed <- sort(unique(age))
  grid <- seq(observed[4], observed[length(observed) - 3], by = 0.05)
  linear <- cbind(1, age - 16)
  hinge <- outer(age, grid, function(a, b) pmax(a - b, 0))
  H <- qr.resid(qr(linear), hinge)
  H <- sweep(H, 2, sqrt(colSums(H^2)), "/")
  best <- which.max(abs(crossprod(H, z$score)))

  # Use one random sign per observed age in each wild bootstrap replicate.
  signs <- matrix(sample(c(-1, 1), 4999L * length(observed), replace = TRUE), nrow = length(observed))
  design <- cbind(linear, hinge[, best])
  projection <- tcrossprod(qr.Q(qr(design)))
  fitted <- drop(projection %*% z$score)
  residual <- (z$score - fitted)/sqrt(1 - diag(projection))
  by_age <- rowsum(diag(residual), age, reorder = TRUE)
  simulated <- drop(crossprod(H, fitted)) + crossprod(H, t(by_age)) %*% signs
  bootstrap <- grid[max.col(t(abs(simulated)), ties.method = "first")]
  ci <- quantile(bootstrap, c(0.025, 0.975), names = FALSE)
  knots[[term]] <- data.table(term, knot = grid[best], lower = ci[1], upper = ci[2])

  # Estimate rates with a separate smooth. The selected knot is not a constraint on the GAM.
  fit <- gam(score ~ s(age_num, k = 5, bs = "cs"), data = z, family = gaussian(), method = "REML")
  stopifnot(isTRUE(fit$converged))
  # Central differences in the interior, one-sided differences at the observed limits.
  x <- seq(min(z$age_num), max(z$age_num), by = 0.025)
  hi <- pmin(max(x), x + 1e-05)
  lo <- pmax(min(x), x - 1e-05)
  upper <- predict(fit, data.frame(age_num = hi), type = "lpmatrix")
  lower <- predict(fit, data.frame(age_num = lo), type = "lpmatrix")
  D <- (upper - lower)/(hi - lo)
  dy <- drop(D %*% coef(fit))
  # The 95% band is simultaneous over ages within a pathway.
  V <- vcov(fit, unconditional = TRUE)
  M <- D %*% t(chol(V))
  se <- sqrt(rowSums(M * M))
  draws <- matrix(rnorm(ncol(M) * 4000L), ncol(M), 4000L)
  sim <- abs((M/se) %*% draws)
  crit <- unname(quantile(sim[cbind(max.col(t(sim), "first"), seq_len(ncol(sim)))], 0.95))
  lower <- dy - crit * se
  upper <- dy + crit * se
  curves[[term]] <- data.table(term, age = x, dy, lower, upper)
}
knot_summary <- rbindlist(knots)
trends <- rbindlist(curves)[term %in% selected]
ggplot(trends, aes(age, dy)) + geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey90") + geom_hline(yintercept = 0,
  linetype = 2) + geom_line() + geom_vline(xintercept = 16.5, colour = "#C0203C") + facet_wrap(~term,
  scales = "free_y", labeller = label_wrap_gen(28)) + labs(x = "Embryonic day", y = "Change in GSVA score per day") +
  theme_classic()
age <- scores$whole$metadata$age_num
means <- sapply(sort(unique(age)), function(a) rowMeans(scores$whole$score[selected, age == a, drop = FALSE]))
colnames(means) <- sort(unique(age))
pheatmap::pheatmap(t(scale(t(means))), cluster_rows = FALSE, cluster_cols = FALSE)

# Summarize the state-specific profiles at their observed ages only.
for (state in c("M", "T", "E")) {
  keep <- scores$state$metadata$analysis_state == state
  ages <- scores$state$metadata$age_num
  days <- sort(unique(ages[keep]))
  values <- sapply(days, function(day) {
    rowMeans(scores$state$score[selected, keep & ages == day, drop = FALSE])
  })
  colnames(values) <- days
  pheatmap::pheatmap(t(scale(t(values))), cluster_rows = FALSE, cluster_cols = FALSE, main = c(M = "NPC",
    T = "PTA", E = "RV-like")[state])
}
