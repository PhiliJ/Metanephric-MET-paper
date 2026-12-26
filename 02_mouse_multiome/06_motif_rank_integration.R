# Rank the same eligible motif models with all three methods, separately by contrast.
library(qs)
library(data.table)
library(RobustRankAggreg)
library(BiGER)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

x <- qread(file.path(results, "98_E16_WNN_DIM5_Monocle2_chromVAR_20261105/inputs/selected_core_analysis_input.qs"))
base <- file.path(results, "100_E16_WNN_DIM5_footprint_CellOracle_20261106")
ids <- rownames(x$chromVAR)
stopifnot(length(ids) == 879)
tb <- fread(file.path(base, "TOBIAS/BINDetect/bindetect_results.txt"))
hint <- fread(file.path(base, "HINT/all879_three_comparison_rankings.csv"))
tb <- tb[match(ids, motif_id)]
stopifnot(identical(tb$motif_id, ids))
state <- x$metadata$core_celltype
means <- sapply(c("NPC", "PTA", "RV"), function(g) rowMeans(x$chromVAR[, state == g]))
pairs <- data.frame(early = c("NPC", "PTA", "NPC"), late = c("PTA", "RV", "RV"), hint = c("T_vs_M",
  "E_vs_T", "E_vs_M"))
rankings <- list()

for (i in seq_len(nrow(pairs))) {
  a <- pairs$early[i]
  b <- pairs$late[i]
  h <- hint[comparison == pairs$hint[i]]
  # BINDetect reports first minus second. The other columns use later minus earlier.
  effect <- cbind(TOBIAS = -tb[[paste(a, b, "change", sep = "_")]], chromVAR = means[, b] - means[,
    a], HINT = h$delta_native_PSplusTC[match(ids, h$motif_ID)])
  rownames(effect) <- ids
  effect <- effect[apply(is.finite(effect), 1, all), ]
  for (direction in c("increase", "decrease")) {
    v <- if (direction == "increase")
      -effect else effect
    r <- apply(v, 2, rank, ties.method = "min")
    mid <- apply(v, 2, rank, ties.method = "average")
    rr <- aggregateRanks(rmat = mid/nrow(v), method = "RRA", exact = FALSE)
    score <- setNames(rr$Score, rr$Name)[rownames(v)]

    # Compare successive BiGER fits to check convergence of means and variances.
    prior <- NULL
    for (budget in c(512L, 1024L, 2048L, 4096L)) {
      z <- BiGER(r = r, n_r = rep(nrow(r), ncol(r)), n_u = rep(0, ncol(r)), mu = rep(0, nrow(r)),
        sigma2_inv = rep(1, ncol(r)), alpha = 1, beta = 1, method_bound = "normal", max_iter = budget,
        return_mu_s2 = TRUE, delta = -1, verbose = -1)
      stopifnot(length(z$convergence) == budget - 1L, all(is.finite(z$mu)), all(is.finite(z$sigma2)),
        all(z$sigma2 > 0))
      dm <- if (is.null(prior))
        Inf else max(abs(prior$mu - z$mu))
      dv <- if (is.null(prior))
        Inf else max(abs(prior$sigma2 - z$sigma2)/pmax(1, abs(z$sigma2)))
      if (dm < 1e-06 && dv < 1e-06)
        break
      prior <- z
    }
    stopifnot(dm < 1e-06, dv < 1e-06)
    key <- paste(b, "vs", a, direction, sep = "_")
    rankings[[key]] <- data.table(motif = rownames(v), RRA = rank(score, ties.method = "min"),
      BiGER = rank(-z$mu, ties.method = "min"))
  }
}
tab <- rbindlist(rankings, idcol = "comparison")
top50 <- tab[RRA <= 50 | BiGER <= 50]
ggplot(tab[grepl("increase", comparison)], aes(RRA, BiGER)) + geom_point(size = 0.6) + geom_abline(slope = 1,
  intercept = 0, linetype = 2) + facet_wrap(~comparison) + coord_equal() + theme_classic()

# Figure 2H shows eight selected models. Compute ranks before picking the rows for the plot.
labels <- setNames(c("SP1", "SP3", "FOS", "JUNB", "FOSB::JUNB", "FOSB::JUN", "FOS::JUNB", "FOSL1::JUN"),
  c("MA0079.5", "MA0746.3", "MA1951.2", "MA1140.3", "MA1136.1", "MA1127.1", "MA1134.2", "MA1129.1"))
focus <- tab[grepl("_increase$", comparison) & motif %in% names(labels)]
focus[, TF := factor(labels[motif], levels = rev(unname(labels)))]
focus[, contrast := sub("_increase$", "", comparison)]
stopifnot(nrow(focus) == 24L, all(focus[, min(c(RRA, BiGER)), by = motif]$V1 <= 50))
ranks <- melt(focus, id.vars = c("TF", "contrast"), measure.vars = c("RRA", "BiGER"), variable.name = "method",
  value.name = "rank")
ggplot(ranks, aes(method, TF, fill = rank)) + geom_tile() + geom_text(aes(label = rank), size = 3) +
  facet_grid(. ~ contrast) + scale_fill_gradient(low = "#83B4EF", high = "white", transform = "log10") +
  theme_minimal() + labs(x = NULL, y = NULL)
