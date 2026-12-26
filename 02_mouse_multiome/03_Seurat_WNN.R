# Figure 2E–G. Fit the full graph, then calculate new PCs and LSI for the selected nuclei.
library(Seurat)
library(Signac)
library(qs)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

SEED <- 20261105L
N <- file.path(results, "93_E16_RNA_WNN_DIM10_30_res100_20261105/native")
q <- qread(file.path(results, "93_E16_RNA_WNN_DIM10_30_res100_20261105/inputs/minimal_WNN_input.qs"))
cells <- colnames(q$raw_RNA)
a <- CreateSeuratObject(q$raw_RNA, meta.data = q$metadata)
a[["ATAC"]] <- CreateAssayObject(q$raw_ATAC)
a <- NormalizeData(a)
pc <- matrix(readBin(file.path(N, "RNA_PCA30.f64"), "double", n = 7147 * 30, size = 8, endian = "little"),
  nrow = 7147, ncol = 30)
rownames(pc) <- cells
colnames(pc) <- paste0("PC_", seq_len(30))
a[["scanpca"]] <- CreateDimReducObject(embeddings = pc, key = "PC_", assay = "RNA")
a[["scanlsi"]] <- CreateDimReducObject(embeddings = q$LSI, key = "LSI_", assay = "ATAC")
a <- FindMultiModalNeighbors(a, reduction.list = list("scanpca", "scanlsi"), dims.list = list(1:10,
  2:10), k.nn = 30, knn.range = 200, l2.norm = TRUE, prune.SNN = 1/15, sd.scale = 1, knn.graph.name = "scan.wknn",
  snn.graph.name = "scan.wsnn", weighted.nn.name = "scan.weighted.nn", modality.weight.name = c("scan.RNA.weight",
    "scan.ATAC.weight"), verbose = FALSE)
a <- RunUMAP(a, nn.name = "scan.weighted.nn", reduction.name = "scan.wnn.umap", reduction.key = "scanWNN_",
  min.dist = 0.3, spread = 1, seed.use = SEED, n.threads = 24, uwot.sgd = FALSE, return.model = FALSE,
  verbose = FALSE)
# The stored Leiden assignments are indexed by barcode. The initial annotation of cluster 12 was
# revised to PTA after marker review.
map <- read.csv(file.path(results, "94_E16_RNA_WNN_DIM10_res120_200_20261105/native/WNN_d10_r200/cells.csv"),
  colClasses = "character")
stopifnot(identical(map$cell, colnames(a)))
a$cluster <- map$seurat_clusters
DimPlot(a, reduction = "scan.wnn.umap", group.by = "cluster", cells = colnames(a)[a$cluster != "0"],
  raster = FALSE)
group <- rep(NA_character_, ncol(a))
group[a$cluster %in% c("2", "6", "7")] <- "NPC"
group[a$cluster %in% c("12", "14")] <- "PTA"
group[a$cluster == "4"] <- "RV"
stopifnot(sum(is.na(group)) == 7147 - 2222)
s <- qread(file.path(results, "26_E16_chromVAR/E16_paired_chromVAR_Seurat.qs"))
cells <- map$cell[!is.na(group)]
a <- subset(s, cells = cells)
a$core_celltype <- group[match(colnames(a), map$cell)]
stopifnot(identical(colnames(a), cells))
DefaultAssay(a) <- "ATAC"
set.seed(SEED)
a <- RunTFIDF(a, assay = "ATAC", method = 1, scale.factor = 10000, verbose = FALSE)
a <- FindTopFeatures(a, assay = "ATAC", min.cutoff = "q0", verbose = FALSE)
a <- RunSVD(a, assay = "ATAC", n = 30, reduction.name = "core.lsi", reduction.key = "CoreLSI_", verbose = FALSE)
N <- file.path(results, "97_E16_RNA_WNN_core_DIM5_30_PHATE_20261105/native")
n <- length(cells)
pc <- matrix(readBin(file.path(N, "WNN/PCA30.f64"), "double", n = n * 30, size = 8, endian = "little"),
  n, 30, dimnames = list(cells, paste0("CorePC_", 1:30)))
a[["core.pca"]] <- CreateDimReducObject(embeddings = pc, key = "CorePC_", assay = "RNA")
DefaultAssay(a) <- "RNA"
set.seed(SEED)
a <- FindMultiModalNeighbors(a, reduction.list = list("core.pca", "core.lsi"), dims.list = list(1:5,
  2:5), k.nn = 30, knn.range = 200, l2.norm = TRUE, prune.SNN = 1/15, sd.scale = 1, knn.graph.name = "core.wknn",
  snn.graph.name = "core.wsnn", weighted.nn.name = "core.weighted.nn", modality.weight.name = c("core.RNA.weight",
    "core.ATAC.weight"), verbose = FALSE)
a <- RunUMAP(a, nn.name = "core.weighted.nn", reduction.name = "core.wnn.umap", reduction.key = "CoreWNN_",
  min.dist = 0.3, spread = 1, seed.use = SEED, n.threads = 24, uwot.sgd = FALSE, return.model = FALSE,
  verbose = FALSE)
DimPlot(a, reduction = "core.wnn.umap", group.by = "core_celltype", label = TRUE, raster = FALSE)
