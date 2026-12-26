# Use the full RNA-positive background for target scores, including cells outside early MET.
library(data.table)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

d <- file.path(results, "105_Figure/Night_review_20261225/data")
section <- fread(file.path(d, "Spatial_cells.csv.gz"))
cells <- fread(file.path(d, "Early_MET_targets_cell_ES.csv.gz"))
programs <- grep("^Multiome_", names(cells), value = TRUE)
params <- fread(file.path(d, "Targets_scale.csv"))
long <- melt(cells, id.vars = c("cell", "stage", "state", "x", "y"), measure.vars = programs, variable.name = "program",
  value.name = "ES", variable.factor = FALSE)
long <- merge(long, params[, .(program = key, mu = mean, sigma = sd)], by = "program")
long[, z := (ES - mu)/sigma]
long[, state := factor(state, levels = c("NPC", "PTA/RV-like"))]
stopifnot(nrow(long) == 7 * 3348)
main <- long[program %in% c("Multiome_SP1", "Multiome_SP3", "Multiome_AP1")]
# Saturate the colour scale only. The block tests use unmodified ES.
ggplot(main, aes(x, y)) + geom_point(data = section, colour = "grey85", size = 0.1) + geom_point(aes(colour = z),
  size = 0.4) + scale_colour_gradient2(low = "#3D6B98", high = "#C0203C", limits = c(-3, 3), oob = scales::squish) +
  facet_grid(stage ~ program) + coord_equal() + theme_void()

ggplot(long, aes(state, z, fill = state)) + geom_violin(trim = TRUE) + geom_jitter(width = 0.09, size = 0.2,
  alpha = 0.4) + geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) + facet_grid(stage ~
  program) + labs(y = "Target gene set score (z)", x = NULL) + theme_classic() + theme(axis.text.x = element_text(angle = 45,
  hjust = 1))
