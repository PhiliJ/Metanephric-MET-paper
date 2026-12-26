# The WNN graph selects cells. Only RNA enters the E16.5 DDRTree fit.
library(monocle)
library(Seurat)
library(qs)
library(ggplot2)
library(data.table)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

x <- qread(file.path(results, "98_E16_WNN_DIM5_Monocle2_chromVAR_20261105/inputs/selected_core_analysis_input.qs"))
md <- x$metadata
counts <- x$counts
SEED <- 20261105L
a <- CreateSeuratObject(counts)
a[["RNA"]] <- SetAssayData(a[["RNA"]], layer = "data", new.data = x$logRNA)
human <- Seurat::cc.genes.updated.2019
gs <- lapply(list(S = human$s.genes, G2M = human$g2m.genes), function(g) unique(rownames(counts)[match(toupper(g),
  toupper(rownames(counts)), nomatch = 0L)]))
stopifnot(all(lengths(gs) >= 20))
set.seed(SEED)
a <- CellCycleScoring(a, s.features = gs$S, g2m.features = gs$G2M, set.ident = FALSE, ctrl = min(lengths(gs)))
md$cycle_S <- a$S.Score
md$cycle_G2M <- a$G2M.Score
md$cycle_Phase <- as.character(a$Phase)
md$full_RNA_UMI <- as.numeric(Matrix::colSums(counts))
rownames(md) <- colnames(counts)
heldout <- c("Six2", "Cited1", "Sall1", "Osr1", "Wt1", "Pax2", "Wnt4", "Fgf8", "Pax8", "Lhx1", "Lef1",
  "Jag1", "Epcam", "Cdh1", "Tjp1", "Tjp2", "Ocln", "Vim", "Cdh2", "Snai1", "Snai2", "Zeb1", "Zeb2",
  "Twist1", "Hnf1b", "Lrp2", "Slc34a1", "Nphs1", "Podxl", "Sp1", "Sp3", "Jun", "Junb", "Jund", "Fos",
  "Fosb", "Fosl1", "Fosl2", "Atf3", "Batf", "Jdp2", "Ovol2")
ordering <- setdiff(x$HVGs, c(heldout, unlist(gs)))
ordering <- ordering[Matrix::rowSums(counts[ordering, ]) > 0]
stopifnot(identical(ordering, x$ordering_genes))
fd <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
cds <- newCellDataSet(x$counts, phenoData = new("AnnotatedDataFrame", data = md), featureData = new("AnnotatedDataFrame",
  data = fd), expressionFamily = negbinomial.size(), lowerDetectionLimit = 0.5)
cds <- estimateSizeFactors(cds)
cds <- setOrderingFilter(cds, ordering)
set.seed(SEED)
cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree", norm_method = "log",
  pseudo_expr = 1, relative_expr = TRUE, residualModelFormulaStr = "~cycle_S+cycle_G2M", verbose = TRUE)
cds <- orderCells(cds)
pd <- as.data.table(pData(cds))
roots <- pd[, .(n = sum(core_celltype == "NPC"), fraction = mean(core_celltype == "NPC")), by = State]
roots <- roots[n >= 20][order(-fraction, -n, as.character(State))]
cds <- orderCells(cds, root_state = as.numeric(as.character(roots$State[1])))
plot_cell_trajectory(cds, color_by = "Pseudotime")
df <- data.frame(x = x$UMAP[, 1], y = x$UMAP[, 2], time = pData(cds)[rownames(x$UMAP), "Pseudotime"])
ggplot(df, aes(x, y, colour = time)) + geom_point(size = 0.7) + coord_equal() + scale_colour_viridis_c(option = "plasma") +
  theme_classic() + labs(x = "UMAP-1", y = "UMAP-2", colour = "Pseudotime")
