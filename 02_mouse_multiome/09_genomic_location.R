# Figure S3. Use a single record per motif and genomic interval for the state union.
library(data.table)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

base <- file.path(results, "105_Figure")
sites <- fread(file.path(base, "Night_review_20261225/data/TOBIAS_all_sites.csv.gz"))
# Convert BED coordinates to one-based centres. The nearest TSS was annotated with GENCODE vM25.
sites[, centre := (TFBS_start + TFBS_end + 1)/2]
sites[, distance := abs(centre - nearest_TSS)]
sites[, bound := NPC | PTA | RV]
sites[, category := fifelse(distance <= 200, "TSS200", fifelse(distance <= 2000, "TSS2000", region))]
# Count the union once at each site. A site may contribute to more than one state.
stopifnot(all(sites$bound == sites$Union), all(sites$category == sites$region))
tab <- list()
for (label in c("NPC", "PTA", "RV", "Union")) {
  # Keep categories with candidate sites but no bound calls in this state.
  tab[[label]] <- sites[, .(bound = sum(get(label)), candidates = .N), by = .(TF, model, region)]
}
counts <- rbindlist(tab, idcol = "state")
counts[, total := sum(bound), by = .(model, state)]
counts[, pct := 100 * bound/total]
counts[, expected := as.numeric(total) * candidates/sum(candidates), by = .(model, state)]
counts[, enrichment := bound/expected]
stopifnot(nrow(counts) == 396L, all(is.finite(counts$enrichment)))
ggplot(counts, aes(model, pct, fill = region)) + geom_col() + coord_flip() + facet_wrap(~state) + theme_classic() +
  labs(x = "Motif", y = "Predicted sites (%)")

# Restrict to the eight preselected windows. Keep the same genomic limits for all three states.
windows <- fread(file.path(base, "Assembly_1236_v16/FigS3_windows.csv"))
for (i in seq_len(nrow(windows))) {
  w <- windows[i]
  region_sites <- sites[bound & TFBS_chr == w$chrom & between(centre, w$window_start, w$window_end)]
  calls <- melt(region_sites, id.vars = c("TF", "centre"), measure.vars = c("NPC", "PTA", "RV"),
    variable.name = "state", value.name = "called")
  plot <- ggplot(calls[called == TRUE], aes(centre, TF, colour = state)) + geom_point() + geom_vline(xintercept = w$TSS,
    linetype = 2) + coord_cartesian(xlim = c(w$window_start, w$window_end)) + facet_grid(state ~
    .) + labs(title = w$gene, x = paste(w$chrom, "(mm10)"), y = NULL) + theme_classic()
  print(plot)
}
