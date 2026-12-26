# Figures 3 and S4. Fit the NPC and epithelial subset separately in each section.
library(Seurat)
library(ggplot2)
library(qs)
library(data.table)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

folder <- file.path(project, "outputs/OMIX014646_Xenium/NPC_epithelial_only/objects")
rules <- jsonlite::fromJSON(file.path(project, "work/Xenium_NPC_epi_recluster_20261030/reviewed_cluster_subtype_map.json"),
  simplifyVector = FALSE)
for (age in c("E14.5", "E18.0")) {
  old <- readRDS(file.path(folder, paste0(age, "_NPC_Epithelial_Seurat.rds")))
  cts <- GetAssayData(old, assay = "RNA", layer = "counts")
  md <- old[[]]
  md$cell <- rownames(md)
  total <- Matrix::colSums(cts)
  detected <- Matrix::colSums(cts > 0)
  eligible <- total > 0
  md$panel_total_counts_rechecked <- as.numeric(total)
  md$panel_detected_genes_rechecked <- as.numeric(detected)
  md$recluster_eligible <- eligible
  sp <- Embeddings(old, "spatial")
  stopifnot(identical(rownames(sp), md$cell), ncol(sp) >= 2)
  md$spatial_x <- sp[, 1]
  md$spatial_y <- sp[, 2]
  fit <- CreateSeuratObject(cts[, eligible, drop = FALSE], meta.data = md[eligible, , drop = FALSE],
    min.cells = 0, min.features = 0, project = paste0("Xenium_NPC_epi_", age))
  DefaultAssay(fit) <- "RNA"
  fit <- NormalizeData(fit, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  fit <- FindVariableFeatures(fit, selection.method = "vst", nfeatures = 2200, verbose = FALSE)
  exclude <- c("Sp1", "Sp3", "Jun", "Junb", "Jund", "Fos", "Fosb", "Fosl1", "Fosl2")
  features <- head(setdiff(VariableFeatures(fit), exclude), 2000)
  stopifnot(length(features) >= 1000)
  VariableFeatures(fit) <- features
  fit <- ScaleData(fit, features = features, verbose = FALSE)
  fit <- RunPCA(fit, features = features, npcs = 30, seed.use = 20261030, verbose = FALSE)
  fit <- FindNeighbors(fit, reduction = "pca", dims = 1:20, k.param = 30, verbose = FALSE)
  resolutions <- c(0.2, 0.4, 0.6, 0.8, 1)
  for (r in resolutions) {
    fit <- FindClusters(fit, resolution = r, algorithm = 1, random.seed = 20261030, verbose = FALSE)
    fit[[paste0("recluster_res_", gsub("\\.", "_", format(r, nsmall = 1)))]] <- as.character(Idents(fit))
  }
  maincol <- "recluster_res_0_6"
  Idents(fit) <- fit[[maincol, drop = TRUE]]
  fit$recluster_primary <- as.character(Idents(fit))
  fit <- RunUMAP(fit, reduction = "pca", dims = 1:20, n.neighbors = 30, min.dist = 0.3, seed.use = 20261030,
    n.threads = 8, verbose = FALSE)
  print(DimPlot(fit, group.by = "recluster_primary", label = TRUE, raster = FALSE))
  print(FeaturePlot(fit, features = c("Cited1", "Wnt4", "Jag1"), raster = FALSE))

  # These annotations refer to the reviewed 0.6 clusters and 1.0 subdivisions.  Leave zero-count
  # cells unassigned. They retain their section coordinates.
  idx <- match(rownames(md), colnames(fit))
  md$recluster_primary <- fit$recluster_primary[idx]
  md$recluster_res_1_0 <- fit$recluster_res_1_0[idx]
  md$marker_subtype <- "Zero RNA / unassigned"
  md$marker_MET_scope <- "Zero RNA / unassigned"
  md$marker_scope_confidence <- "unassigned"
  md$marker_evidence <- NA_character_
  for (r in rules$assignments) {
    if (r$stage != age)
      next
    ix <- !is.na(md$recluster_primary) & md$recluster_primary == r$primary_cluster
    if (!is.null(r$fine_resolution_1_0))
      ix <- ix & md$recluster_res_1_0 == r$fine_resolution_1_0
    md$marker_subtype[ix] <- r$subtype
    md$marker_MET_scope[ix] <- r$scope
    md$marker_scope_confidence[ix] <- r$confidence
    md$marker_evidence[ix] <- r$evidence
  }
  print(table(md$marker_subtype))
}

# Join the two sections using the section-qualified cell identifiers.  The displayed early
# population combines the two induced / early epithelial labels.
x <- qread(file.path(project, "work/Figure_20261116_Fig2_Fig3/data/xenium.qs"))
md <- as.data.table(x$metadata)
early <- md[early_two_class_scope == TRUE]
early[, state := ifelse(six_class_annotation == "uninducedNPC", "NPC", "PTA/RV-like")]
stopifnot(nrow(md) == 40050, nrow(early) == 3348)
print(early[, .N, by = .(stage, state)])
ggplot(md, aes(spatial_x, spatial_y)) + geom_point(colour = "grey85", size = 0.15) + geom_point(data = early,
  aes(colour = state), size = 0.45) + scale_colour_manual(values = c(NPC = "#3975AB", `PTA/RV-like` = "#C0203C")) +
  facet_wrap(~stage) + coord_equal() + theme_void()
