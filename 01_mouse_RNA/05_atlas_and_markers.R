# Figures 1 and S1. Keep the parent atlas and the reclustered core separate.
library(qs)
library(Seurat)
library(ggplot2)
library(data.table)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

atlas <- qread(file.path(results, "84_alltime_gene200_DIM25_DIM30_res150_200_NPC_Stroma_20261103/objects/alltime_46209_DIM25_DIM30_res150to200_NPC_Stroma_Seurat.qs"))
# Marker review of the stored DIM25 graph at resolution 2.0.  The same integer labels need not
# identify the same populations after a new fit.
annotation <- c(`0` = "Mixed erythroid / Unresolved", `1` = "NPC", `2` = "Stroma", `3` = "NPC", `4` = "Stroma",
  `5` = "Stroma", `6` = "Stroma", `7` = "Early distal", `8` = "Stroma", `9` = "Stroma", `10` = "Stroma",
  `11` = "Stroma", `12` = "Stroma", `13` = "Myeloid", `14` = "Early proximal", `15` = "PTA", `16` = "Ureteric",
  `17` = "Stroma", `18` = "Stroma", `19` = "Stroma", `20` = "RV/CSB", `21` = "Early distal", `22` = "Stroma",
  `23` = "PTA", `24` = "NPC", `25` = "Collecting", `26` = "Glomerular precursor (Podocyte/PEC-like)",
  `27` = "NPC", `28` = "Ureteric", `29` = "LOH/TAL", `30` = "NPC", `31` = "Ureteric", `32` = "Podocyte",
  `33` = "Endothelial", `34` = "Endothelial", `35` = "CNT", `36` = "Early proximal", `37` = "PT",
  `38` = "Endothelial", `39` = "Podocyte")
labels <- unname(annotation[as.character(atlas$seurat_clusters_d25_r200)])
stopifnot(all(labels == atlas$celltype_d25_r200))
Idents(atlas) <- "celltype_d25_r200"
table(atlas$seurat_clusters_d25_r200, Idents(atlas))
visible <- colnames(atlas)[Idents(atlas) != "Mixed erythroid / Unresolved"]
stopifnot(ncol(atlas) == 46209, length(visible) == 46061)
DimPlot(atlas, reduction = "scanUMAP25", cells = visible, group.by = "celltype_d25_r200", label = TRUE,
  repel = TRUE, raster = FALSE)
set.seed(1239282841)  # Share the plotting order between the two metadata views.
draw_order <- sample(visible)
DimPlot(atlas, reduction = "scanUMAP25", cells = draw_order, group.by = c("study", "age"), raster = FALSE)

md <- as.data.table(atlas[[]][visible, ])
composition <- md[, .N, by = .(age_num, celltype_d25_r200)]
ggplot(composition, aes(factor(age_num), N, fill = celltype_d25_r200)) + geom_col(position = "fill") +
  labs(x = "Embryonic day", y = "Fraction", fill = "Cell type") + theme_classic()
coverage <- md[, .N, by = .(study, age_num)]
ggplot(coverage, aes(age_num, study, size = N, colour = study)) + geom_point() + scale_size_area(max_size = 9) +
  theme_classic()

# Standardize each marker across the 16 original groups before hiding the mixed group.
panel <- fread(file.path(results, "105_Figure/Fig1/B_canonical_top5_marker_selection.csv"))
panel <- panel[measured == TRUE]
mat <- GetAssayData(atlas, assay = "RNA", layer = "data")[panel$gene, ]
avg <- sapply(unique(panel$group), function(k) {
  Matrix::rowMeans(mat[, Idents(atlas) == k, drop = FALSE])
})
scaled <- t(scale(t(avg)))
scaled[!is.finite(scaled)] <- 0
hidden <- "Mixed erythroid / Unresolved"
pheatmap::pheatmap(scaled[panel$group != hidden, colnames(scaled) != hidden], cluster_rows = FALSE,
  cluster_cols = FALSE)

# Select all cells in the three reviewed parent populations before reclustering.
parent <- WhichCells(atlas, idents = c("NPC", "PTA", "RV/CSB"))
core <- qread(file.path(results, "89_core_DIM5_res030_PTA_unified_20261103/objects/core12758_all30cases_PTA_unified_Seurat.qs"))
stopifnot(setequal(parent, colnames(core)))
# Cluster 6 remains RV-like, with uncertainty at the proximal boundary.
map <- c(`0` = "PTA", `1` = "PTA", `2` = "NPC", `3` = "NPC", `4` = "PTA", `5` = "NPC", `6` = "RV-like")
labels <- unname(map[as.character(core$seurat_clusters_d05_r030)])
stopifnot(all(labels == core$celltype_d05_r030))
Idents(core) <- factor(labels, levels = c("NPC", "PTA", "RV-like"))
DimPlot(core, reduction = "coreUMAP5", raster = FALSE, label = TRUE)
FeaturePlot(core, features = c("Cited1", "Wnt4", "Hnf1b"), reduction = "coreUMAP5", raster = FALSE)

# The marker dot plot uses two assays. A nonzero raw UMI defines detection.
markers <- c("Six2", "Cited1", "Eya1", "Crym", "Osr1", "Wnt4", "Sfrp2", "Pax8", "Lhx1", "Lef1", "Hnf1b",
  "Epcam", "Cdh1", "Cdh6", "Jag1")
raw <- GetAssayData(core, assay = "RNA_RAW", layer = "counts")[markers, ]
expr <- GetAssayData(core, assay = "RNA", layer = "data")[markers, ]
dots <- list()
for (state in levels(Idents(core))) {
  cells <- WhichCells(core, idents = state)
  dots[[state]] <- data.table(state = state, gene = markers, detected = 100 * Matrix::rowMeans(raw[,
    cells] >= 1), expression = Matrix::rowMeans(expr[, cells]))
}
dots <- rbindlist(dots)
dots[, z := as.numeric(scale(expression)), by = gene]
ggplot(dots, aes(factor(gene, levels = markers), state, size = detected, colour = z)) + geom_point() +
  scale_size_area(max_size = 6, limits = c(0, 100)) + scale_colour_gradient2(low = "#3D6B98", high = "#C0203C") +
  labs(x = NULL, y = NULL, size = "Detected (%)", colour = "Mean RNA (z)") + theme_classic() + theme(axis.text.x = element_text(angle = 45,
  hjust = 1))
