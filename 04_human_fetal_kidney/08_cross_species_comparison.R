# Figure S7E–F. Each assay has its own scale and coverage.
library(data.table)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

src <- file.path(results, "105_Figure/Assembly_1236_v16")
x <- fread(file.path(src, "FigS7E_H17_relative.csv"), na.strings = c("", "NA"))
# Use the original signed differences only. Missing human RV chromatin stays missing.
x <- x[, .(TF, species, method, contrast, delta, motif_model)]
x[, q75 := quantile(abs(delta), 0.75, na.rm = TRUE), by = .(species, method)]
x[, scaled := delta/q75]
x[, relative := 100 * scaled/max(abs(scaled), na.rm = TRUE), by = TF]
x[, direction := factor(sign(delta), levels = c(-1, 0, 1), labels = c("Decrease", "Zero", "Increase"))]
ggplot(x, aes(method, TF, fill = relative)) + geom_tile() + scale_fill_gradient2(low = "#3D6B98", high = "#C0203C",
  limits = c(-100, 100), na.value = "grey85") + facet_grid(. ~ species + contrast, scales = "free_x",
  space = "free_x") + theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(fill = "Relative change (%)", x = NULL, y = NULL)

# Direction is computed from signed effects. Keep unsupported epithelial comparisons grey.
orthologs <- fread(file.path(src, "FigS7F_ortholog_direction.csv"), na.strings = c("", "NA"))
orthologs[, direction := factor(sign(value), levels = c(-1, 0, 1), labels = c("Decrease", "Zero",
  "Increase"))]
ggplot(orthologs, aes(method, TF, fill = direction)) + geom_tile() + facet_grid(. ~ stage) + scale_fill_manual(values = c(Decrease = "#3D6B98",
  Zero = "white", Increase = "#C0203C"), na.value = "grey85") + theme_classic() + theme(axis.text.x = element_text(angle = 45,
  hjust = 1)) + labs(x = NULL, y = NULL)
