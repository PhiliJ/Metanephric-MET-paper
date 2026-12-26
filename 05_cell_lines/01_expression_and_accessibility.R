# Figures 4, S5 and S6. The original bulk assays were supplied as processed tables.  logfck,
# group labels and P2 are archived values. No differential model is refitted here.
library(data.table)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

archive <- Sys.getenv("MET_CELL_LINES", "data/cell_lines")
rna <- fread(file.path(archive, "Fig1/3. mKs vol/mKs log2exp.txt"))
protein <- fread(file.path(archive, "Fig1/6. Proteo vol/Pro log2exp.txt"))
atac <- fread(file.path(archive, "Fig3/2diff/atac_manorm.txt"))
stopifnot(nrow(rna) == 16334, nrow(protein) == 5426, nrow(atac) == 56977)
ggplot(rna, aes(mK3, mK4, colour = logfck)) + geom_point(size = 0.4) + scale_colour_gradient2(low = "#3D6B98",
  high = "#C0203C", limits = c(-10, 10), oob = scales::squish) + theme_classic() + labs(x = "mK3 log2 RNA",
  y = "mK4 log2 RNA", colour = "Log fold change")
ggplot(protein, aes(k3, k4, colour = type)) + geom_point(size = 0.5) + theme_classic() + labs(x = "mK3 log2 protein",
  y = "mK4 log2 protein")
ggplot(atac, aes(logfc, P2, colour = type)) + geom_point(size = 0.35) + labs(x = "Log fold change",
  y = expression(-log[10](P))) + theme_classic()

# Archived gene set enrichment results retain their original p-values.
dir <- file.path(results, "105_Figure/Assembly_1236_v16")
gsea <- fread(file.path(dir, "FigS5_GSEA.csv"))
ggplot(gsea, aes(NES, reorder(ID, NES), size = N, colour = P)) + geom_point() + geom_vline(xintercept = 0,
  linetype = 2) + theme_classic() + labs(y = NULL, size = "Genes")
regions <- fread(file.path(dir, "Fig5A_location.csv"))
ggplot(regions, aes(Type, Percentage, fill = Location)) + geom_col() + coord_flip() + theme_classic() +
  labs(x = NULL, y = "Sites (%)")
