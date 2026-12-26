# Figures 2A and S1. The raw UMI matrix and the corrected log expression serve different
# purposes.
library(Seurat)
library(monocle)
library(qs)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

s <- qread(file.path(results, "89_core_DIM5_res030_PTA_unified_20261103/objects/core12758_all30cases_PTA_unified_Seurat.qs"))
raw <- GetAssayData(s, assay = "RNA_RAW", layer = "counts")
log_rna <- GetAssayData(s, assay = "RNA", layer = "data")
m <- s[[]]
m$analysis_state <- as.character(m$state_d05_r030)
stopifnot(identical(rownames(m), colnames(raw)), nrow(m) == 12758)
# Re-express the original NumPy marker scores in R. Use the population SD here.
maintenance <- c("Six2", "Cited1", "Eya1", "Sall1", "Osr1", "Meox1", "Uncx", "Gdnf")
induction <- c("Wnt4", "Fgf8", "Lef1", "Sp5")
expr <- as.matrix(log_rna[c(maintenance, induction), ])
centered <- expr - rowMeans(expr)
z <- centered/sqrt(rowMeans(centered^2))
z[z < -2] <- -2
z[z > 8] <- 8
maint <- colMeans(z[maintenance, ])
ind <- colMeans(z[induction, ])
npc <- m$analysis_state == "M"
detected <- Matrix::colSums(raw[c("Six2", "Cited1", "Eya1"), ] >= 1)
m$anchor <- npc & maint >= quantile(maint[npc], 0.75) & ind <= median(ind[npc]) & detected >= 2

# Exclude annotation, candidate regulator, readout and cell-cycle genes before ordering.
panels <- list(NPC = c("Six2", "Cited1", "Eya1", "Sall1", "Osr1", "Meox1", "Gdnf"), Induction = c("Wnt4",
  "Fgf8", "Lef1", "Sp5"), Early_nephron = c("Pax8", "Lhx1", "Jag1", "Cdh6", "Hnf1b", "Notch2"), Epithelial = c("Epcam",
  "Cdh1", "Krt8", "Krt18", "Tjp1", "Tjp2", "Ocln", "Pard3", "Crb3", "Mpp5", "Dlg1"), Proximal = c("Hnf4a",
  "Lrp2", "Cubn", "Slc34a1", "Slc5a2", "Folr1", "Dpp4", "Cpn1", "Dab2"), Distal = c("Pou3f3", "Tfap2b",
  "Irx1", "Irx2", "Slc12a1", "Umod", "Kcnj1"), Glomerular = c("Wt1", "Mafb", "Podxl", "Nphs1", "Nphs2",
  "Synpo"), Cycle = c("Mki67", "Top2a", "Cdk1", "Ccnb1", "Ube2c", "Birc5", "Mcm5", "Pcna", "Tyms",
  "Fen1", "Mcm2", "Mcm4"), Stroma = c("Foxd1", "Pdgfra", "Dcn", "Col1a1", "Col3a1"), Immune = c("Ptprc",
  "Lyz2", "Tyrobp"), Erythroid = c("Alas2", "Gypa", "Slc4a1", "Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt"))
regulators <- c("Sp1", "Sp3", "Jun", "Junb", "Jund", "Fos", "Fosb", "Fosl1", "Fosl2", "Atf3", "Batf",
  "Jdp2", "Six2", "Pax8", "Ovol2", "Lhx1", "Hnf1b")
readouts <- c("Six2", "Cited1", "Sall1", "Osr1", "Wt1", "Pax2", "Wnt4", "Fgf8", "Pax8", "Lhx1", "Lef1",
  "Jag1", "Epcam", "Cdh1", "Tjp1", "Tjp2", "Ocln", "Vim", "Cdh2", "Snai1", "Snai2", "Zeb1", "Zeb2",
  "Twist1", "Hnf1b", "Lrp2", "Slc34a1", "Nphs1", "Podxl")
cycle <- unique(unlist(Seurat::cc.genes.updated.2019))
cycle_mouse <- rownames(raw)[toupper(rownames(raw)) %in% toupper(cycle)]
ordering <- setdiff(VariableFeatures(s), c(unlist(panels), regulators, readouts, cycle_mouse))
ordering <- ordering[Matrix::rowSums(raw[ordering, ]) > 0]
stopifnot(length(ordering) == 2860)

set.seed(20261104)
fd <- data.frame(gene_short_name = rownames(raw), row.names = rownames(raw))
cds <- newCellDataSet(raw, phenoData = new("AnnotatedDataFrame", data = m), featureData = new("AnnotatedDataFrame",
  data = fd), expressionFamily = negbinomial.size(), lowerDetectionLimit = 0.5)
cds <- estimateSizeFactors(cds)
cds <- setOrderingFilter(cds, ordering)
cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree", norm_method = "log",
  pseudo_expr = 1, relative_expr = TRUE, residualModelFormulaStr = "~study")
cds <- orderCells(cds)

# Choose the root by anchor enrichment. All branches remain in the trajectory.
library(data.table)
pd <- data.table::as.data.table(pData(cds))
roots <- pd[, .(anchors = sum(anchor), fraction = mean(anchor), npc_fraction = mean(analysis_state ==
  "M")), by = State]
roots <- roots[anchors >= 20 & npc_fraction >= 0.5]
roots <- roots[order(-fraction, -anchors, -npc_fraction, as.character(State))]
stopifnot(nrow(roots) > 0)
cds <- orderCells(cds, root_state = as.numeric(as.character(roots$State[1])))
plot_cell_trajectory(cds, color_by = "Pseudotime")
s$Pseudotime <- pData(cds)[colnames(s), "Pseudotime"]
FeaturePlot(s, features = "Pseudotime", reduction = "coreUMAP5", raster = FALSE) + scale_colour_viridis_c(option = "plasma")
