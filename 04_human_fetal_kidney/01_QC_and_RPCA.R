# Human fetal nephron RNA. Rebuild the atlas from the QC-passing cells.
library(qs)
library(Seurat)
library(ggplot2)
library(Matrix)
project <- Sys.getenv("MET_ROOT", "../..")
human <- file.path(project, "outputs", "human_MET_night_20261025")

x <- qread(file.path(human, "11_fetal_celltype_subtype_MET_core_audit_20261028/fetal_31276_audited_major_subtype_Seurat.qs"))
md <- x[[]]
cnt <- GetAssayData(x, assay = "RNA", layer = "counts")
md$qc_counts_recomputed <- as.numeric(Matrix::colSums(cnt))
md$qc_features_recomputed <- as.numeric(Matrix::colSums(cnt > 0))
mt <- grep("^MT-", rownames(cnt), value = TRUE)
ribo <- grep("^RP[SL][0-9]", rownames(cnt), value = TRUE)
md$qc_mito_percent <- 100 * as.numeric(Matrix::colSums(cnt[mt, , drop = FALSE]))/md$qc_counts_recomputed
md$qc_ribo_percent <- 100 * as.numeric(Matrix::colSums(cnt[ribo, , drop = FALSE]))/md$qc_counts_recomputed

# Compute thresholds within each GSM. Neither mitochondrial nor ribosomal signal alone excludes a
# cell.
thresholds <- do.call(rbind, lapply(unique(md$GSM), function(g) {
  ii <- which(md$GSM == g)
  lc <- log10(md$qc_counts_recomputed[ii])
  lf <- log10(md$qc_features_recomputed[ii])
  mm <- md$qc_mito_percent[ii]
  data.frame(GSM = g, lower_counts_3MAD = 10^(median(lc) - 3 * mad(lc)), lower_features_3MAD = 10^(median(lf) -
    3 * mad(lf)), upper_mito_3MAD = median(mm) + 3 * mad(mm), upper_ribo_3MAD = median(md$qc_ribo_percent[ii]) +
    3 * mad(md$qc_ribo_percent[ii]))
}))
ii <- match(md$GSM, thresholds$GSM)
md$flag_low_counts_3MAD <- md$qc_counts_recomputed < thresholds$lower_counts_3MAD[ii]
md$flag_low_features_3MAD <- md$qc_features_recomputed < thresholds$lower_features_3MAD[ii]
md$flag_high_mito_3MAD <- md$qc_mito_percent > thresholds$upper_mito_3MAD[ii]
md$flag_high_ribo_3MAD <- md$qc_ribo_percent > thresholds$upper_ribo_3MAD[ii]
cl <- as.character(md$nephron_cluster)
# Cluster 10 here belongs to the original 31,276-nucleus analysis.
md$qc_concordant_low_quality <- md$flag_low_counts_3MAD & md$flag_low_features_3MAD & (md$flag_high_mito_3MAD |
  md$flag_high_ribo_3MAD)
md$primary_analysis_include <- cl != "10" & !md$qc_concordant_low_quality
keep <- rownames(md)[md$primary_analysis_include]
stopifnot(length(keep) == 29683)
x <- CreateSeuratObject(cnt[, keep], meta.data = md[keep, ])
x[["RNA"]] <- split(x[["RNA"]], f = x$GSM)
x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE)
x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000, verbose = TRUE)
x <- ScaleData(x, features = VariableFeatures(x), verbose = TRUE)
x <- RunPCA(x, features = VariableFeatures(x), npcs = 30, seed.use = 20261028, verbose = TRUE)
x <- IntegrateLayers(x, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "QC.rpca",
  normalization.method = "LogNormalize", dims = 1:30, verbose = TRUE)
x <- FindNeighbors(x, reduction = "QC.rpca", dims = 1:30, k.param = 20, graph.name = c("QC_nn", "QC_snn"),
  verbose = TRUE)
x <- FindClusters(x, graph.name = "QC_snn", resolution = c(0.6, 1), algorithm = 1, random.seed = 20261028,
  verbose = TRUE)
x$QC_rebuild_cluster <- as.character(x[["QC_snn_res.1"]][, 1])
Idents(x) <- x$QC_rebuild_cluster
pc <- Embeddings(x, "QC.rpca")
set.seed(20261028)
u <- uwot::umap(pc[, 1:20], n_neighbors = 30, metric = "cosine", n_epochs = 500, min_dist = 0.3, init = "spectral",
  n_sgd_threads = 1)
rownames(u) <- colnames(x)
colnames(u) <- c("UMAP_1", "UMAP_2")
x[["umap.QC.d20"]] <- CreateDimReducObject(u, key = "UMAP_", assay = "RNA")
DimPlot(x, reduction = "umap.QC.d20", group.by = "QC_rebuild_cluster", raster = FALSE)

# Resume from the reviewed atlas. The parent graph used 30 PCs, even though its UMAP used 20.
atlas <- qread(file.path(human, "13_fetal_QC_rebuild_mouse_alignment_20261028/fetal_QC_rebuilt_reviewed_all29683_Seurat.qs"))
DimPlot(atlas, reduction = "umap.QC.d20", group.by = "QC_major_type", raster = FALSE)
parent <- c("0", "3", "4", "5", "9", "17", "18")
cells <- colnames(atlas)[atlas$QC_rebuild_cluster %in% parent]
stopifnot(length(cells) == 9681)
x <- CreateSeuratObject(GetAssayData(atlas, assay = "RNA", layer = "counts")[, cells], meta.data = atlas[[]][cells,
  ])

# Refit the lineage graph after excluding cell-cycle and focus TFs from the variable genes.
set.seed(20261029)
cc <- Seurat::cc.genes.updated.2019
ccgenes <- unique(c(cc$s.genes, cc$g2m.genes, "MKI67", "TOP2A", "CENPF", "UBE2C", "CCNB1", "CCNB2",
  "CDK1", "PCNA", "MCM5", "TYMS"))
targets <- c("SP1", "SP3", "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF3", "BATF",
  "JDP2")
x[["RNA"]] <- split(x[["RNA"]], f = x$GSM)
x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
features <- setdiff(VariableFeatures(x), targets)
z <- x
f <- setdiff(features, ccgenes)
VariableFeatures(z) <- f
z <- ScaleData(z, features = f, verbose = FALSE)
z <- RunPCA(z, features = f, npcs = 30, seed.use = 20261029, verbose = FALSE)
z <- IntegrateLayers(z, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "core.rpca",
  normalization.method = "LogNormalize", features = f, dims = 1:30, verbose = TRUE)
z <- FindNeighbors(z, reduction = "core.rpca", dims = 1:20, k.param = 20, graph.name = c("core_nn",
  "core_snn"), verbose = FALSE)
z <- FindClusters(z, graph.name = "core_snn", resolution = c(0.4, 0.8, 1.2, 1.6), algorithm = 1, random.seed = 20261029,
  verbose = FALSE)
z <- JoinLayers(z, assay = "RNA")
z <- CellCycleScoring(z, s.features = intersect(cc$s.genes, rownames(z)), g2m.features = intersect(cc$g2m.genes,
  rownames(z)), set.ident = FALSE, seed = 20261029)
z$core_cluster <- as.character(z[["core_snn_res.1.2"]][, 1])
Idents(z) <- z$core_cluster
# Use the reviewed core_cluster field. The general seurat_clusters field also held a sensitivity
# fit.
x <- qread(file.path(human, "16_fetal_core_recluster_20261029/02_independently_reclustered_core9681_Seurat.qs"))
review <- read.csv(file.path(human, "16_fetal_core_recluster_20261029/reviewed_cluster_annotation.csv"))
x$core_celltype <- review$celltype[match(x$core_cluster, review$cluster)]
md <- x[[]]
pc <- Embeddings(x, "core.rpca")
design <- cbind(intercept = 1, S = md$S.Score, G2M = md$G2M.Score)
adjusted <- lm.fit(design, pc)$residuals
dimnames(adjusted) <- dimnames(pc)
set.seed(20261029)
u <- uwot::umap(adjusted[, 1:20], n_neighbors = 30, metric = "cosine", n_epochs = 500, min_dist = 0.3,
  init = "spectral", n_threads = 24L, n_sgd_threads = 1, verbose = TRUE)
# Removing the linear S and G2M components changes display coordinates only.
d <- data.frame(x = u[, 1], y = u[, 2], state = md$core_celltype)
ggplot(d, aes(x, y, colour = state)) + geom_point(size = 0.45) + coord_equal() + theme_classic() +
  labs(x = "UMAP-1", y = "UMAP-2")
