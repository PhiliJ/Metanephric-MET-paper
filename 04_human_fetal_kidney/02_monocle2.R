# Human RNA trajectory. The epithelializing group includes heterogeneous nephron states.
library(Seurat)
library(monocle)
library(qs)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
human <- file.path(project, "outputs", "human_MET_night_20261025")

x <- qread(file.path(human, "17_fetal_core_score_remap_20261029/core9681_cycle_adjusted_native_scores_mapped_Seurat.qs"))
cnt <- GetAssayData(x, assay = "RNA", layer = "counts")
md <- x[[]]
md$cell <- colnames(x)
TF6 <- c("SP1", "SP3", "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF3", "BATF", "JDP2")
MARK6 <- c("SIX2", "CITED1", "EYA1", "SALL1", "OSR1", "WT1", "WNT4", "PAX8", "LHX1", "LEF1", "FGF8",
  "CDH1", "EPCAM", "HNF1B", "JAG1", "OCLN", "CLDN1", "TJP1", "VIM", "CDH2", "SNAI1", "SNAI2", "ZEB1",
  "HNF4A", "CDH6", "POU3F3")
CONTROL6 <- c("SIX2", "PAX8", "LHX1", "HNF1B", "OVOL2", "GRHL2")
ATLAS_MARKERS <- list(NPC = c("EYA1", "ITGA8", "BMPER", "SIX2", "CITED1"), Podocyte = c("NPHS1", "NPHS2",
  "WT1", "MAFB", "PODXL"), PEC = c("CLDN1", "AKAP12", "ALDH1A2", "CCN2", "PAX8"), PT = c("HNF4A",
  "LRP2", "CUBN", "SLC3A1", "SLC34A1"), DN = c("SLC12A1", "UMOD", "SLC12A3", "GATA3", "HNF1B"), `Developing nephron` = c("WNT4",
  "LHX1", "PAX8", "JAG1", "CDH6"), `IC-like` = c("FOXI1", "SLC4A9", "SLC26A4", "ATP6V1B1", "ATP6V0D2"))
marker_all <- unique(c(unlist(ATLAS_MARKERS), MARK6, TF6, CONTROL6, "BMPER", "ITGA8", "MEOX1", "EYA1",
  "GDNF", "MKI67", "TOP2A", "SIM2", "NPHS1", "LRP2"))
cycle <- unique(unlist(Seurat::cc.genes.updated.2019))
exclude <- unique(c(marker_all, cycle))
hv <- VariableFeatures(x)
detection <- Matrix::rowSums(cnt > 0)
ordering <- head(setdiff(hv[detection[hv] >= ceiling(0.01 * ncol(cnt))], exclude), 2000)
stopifnot(length(ordering) >= 500)
md$log10UMI <- log10(1 + md$nCount_RNA)
ord <- ordering
fd <- data.frame(gene_short_name = rownames(cnt), row.names = rownames(cnt))
cds <- newCellDataSet(cnt, phenoData = methods::new("AnnotatedDataFrame", data = md), featureData = methods::new("AnnotatedDataFrame",
  data = fd), expressionFamily = negbinomial.size(), lowerDetectionLimit = 0.5)
cds <- estimateSizeFactors(cds)
cds <- setOrderingFilter(cds, ord)
set.seed(20261117)
cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree", norm_method = "log",
  pseudo_expr = 1, relative_expr = TRUE, residualModelFormulaStr = "~log10UMI+S.Score+G2M.Score")
cds <- orderCells(cds)
pd <- pData(cds)
# Choose the state most enriched in uninduced NPCs among eligible states.
ev <- do.call(rbind, lapply(split(seq_len(nrow(md)), as.character(pd$State)), function(ii) data.frame(State = as.character(pd$State[ii[1]]),
  cells = length(ii), NPC_cells = sum(md$core_celltype[ii] == "uninducedNPC"), NPC_fraction = mean(md$core_celltype[ii] ==
    "uninducedNPC"))))
can <- ev[ev$NPC_cells >= 20 & ev$NPC_fraction >= 0.5, , drop = FALSE]
stopifnot(nrow(can) > 0)
can <- can[order(-can$NPC_fraction, -can$NPC_cells, as.numeric(can$State)), ]
root <- as.numeric(can$State[1])
cds <- orderCells(cds, root_state = root)
plot_cell_trajectory(cds, color_by = "Pseudotime")
x$Pseudotime <- pData(cds)[colnames(x), "Pseudotime"]
FeaturePlot(x, features = "Pseudotime", reduction = "umap", raster = FALSE) + scale_colour_viridis_c(option = "plasma")
