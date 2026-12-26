# Figure 5B. Each interval is on mm10. Require a common TF label, target gene and chromosome.
library(data.table)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

folder <- file.path(project, "work/GitHub_figures_v16/data/cell_lines")
# These are the filtered site records for the 14 candidate genes selected for display.
a <- as.data.table(readRDS(file.path(folder, "footprint_sites.rds")))
b <- as.data.table(readRDS(file.path(folder, "multiome_sites.rds")))
measured <- readRDS(file.path(folder, "measured_targets.rds"))
markers <- read.csv(file.path(folder, "marker_panel_genes.csv"))$gene

# The inputs have already been filtered by the respective promoter and footprint rules.  RGT
# interval starts are 1-based. TOBIAS starts are 0-based BED coordinates.
hits <- merge(a, b, by = c("TF", "Target", "Chromosome"), allow.cartesian = TRUE)
hits[, overlap_bp := pmin(End1, TFBS_end) - pmax(Start1, TFBS_start + 1L) + 1L]
hits[, program := ifelse(TF %in% c("SP1", "SP3"), TF, "AP1")]
hits[, measured_target := paste(program, Target) %in% paste(measured$program, measured$target)]
# Extra targets, beyond the named figure markers, require measured program membership and the
# original matched-state network support flag for the same site.
pairs <- hits[overlap_bp >= 1L & (Target %in% markers | (candidate_peer & measured_target))]
# Multiple transcripts can annotate the same site. Count each pair of intervals once.
pairs <- unique(pairs)
pairs[, TOBIAS_start1 := TFBS_start + 1L]
stopifnot(nrow(pairs) == 108L)

links_by_tf <- pairs[, .(condition = if (uniqueN(Cell_line) == 2L) "Both" else Cell_line[1L]), by = .(tf = TF,
  target = Target)]
links_by_tf[, group := ifelse(tf %in% c("SP1", "SP3"), "SP1/3", "AP-1")]

stopifnot(nrow(links_by_tf) == 24, uniqueN(links_by_tf$target) == 14)
# A dot represents a supported motif–target pair, irrespective of how many intervals overlap.
ggplot(links_by_tf, aes(target, tf, colour = condition)) + geom_point(size = 3) + scale_colour_manual(values = c(mK3 = "#3D6B98",
  mK4 = "#C0203C", Both = "#795396")) + theme_bw() + theme(axis.text.x = element_text(angle = 45,
  hjust = 1)) + labs(x = "Candidate target", y = "Motif model", colour = "Overlap")
