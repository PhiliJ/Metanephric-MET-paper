# Initial Seurat analysis of the five GEO studies and OMIX014646.  These clusters supplied the
# broad kidney context for the subsequent QC pass.
library(Seurat)
library(Matrix)
library(ggplot2)
set.seed(42)
project <- Sys.getenv("MET_ROOT", "../..")
raw <- Sys.getenv("MET_RAW", file.path(project, "raw"))
samples <- read.delim(file.path(project, "work/scrna_MET/samples.tsv"))
samples <- subset(samples, role == "primary")

# Apply the original QC mask and inspect clustering within each GEO unit.  prepared_dir points to
# the feature, barcode and Matrix Market files.
for (i in seq_len(nrow(samples))) {
  unit <- samples$unit[i]
  cnt <- Read10X(samples$prepared_dir[i], gene.column = 2, unique.features = TRUE)
  md <- read.delim(file.path(project, "outputs/scRNA_MET/original_QC", paste0(unit, "_cell_QC.tsv.gz")),
    check.names = FALSE)
  rownames(md) <- md$cell
  md <- md[colnames(cnt), ]
  stopifnot(all(Matrix::colSums(cnt) == md$nCount_input), all(Matrix::colSums(cnt > 0) == md$nFeature_input))
  obj <- CreateSeuratObject(cnt, project = unit, meta.data = md)
  keep <- toupper(as.character(md$qc_paper_or_fallback)) == "TRUE"
  obj <- subset(obj, cells = md$cell[keep])
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = 2500)
  obj <- ScaleData(obj, features = VariableFeatures(obj))
  obj <- RunPCA(obj, npcs = 30)
  obj <- FindNeighbors(obj, dims = 1:30)
  obj <- FindClusters(obj, resolution = 0.5)
  obj <- RunUMAP(obj, dims = 1:30, n.neighbors = 30)
  print(DimPlot(obj, group.by = "seurat_clusters", raster = FALSE) + ggtitle(unit))
}

# OMIX uses the authors' kidney annotations and the supplied native mitochondrial QC.  The list
# of stages preserves the order of the acquisition manifest.
official <- jsonlite::fromJSON(file.path(raw, "_provenance/OMIX014646_scRNA_20261016/official_files.json"))
stages <- sub(" count data", "", official$description)
for (stage in stages) {
  src <- file.path(raw, "mouse/OMIX014646/scRNA_kidney", stage)
  counts <- Read10X(src, gene.column = 2, unique.features = TRUE)
  md <- read.delim(gzfile(file.path(src, "metadata.tsv.gz")), row.names = 1, check.names = FALSE)
  stopifnot(identical(colnames(counts), rownames(md)), all(colSums(counts) == md$nCount_input), all(md$new_level2_organORlineages %in%
    c("Kidney epithelial cells", "Kidney mesenchymal cells", "Renal ECs")))
  md$qc_eligible <- toupper(as.character(md$qc_eligible)) == "TRUE"
  md$author_organ <- md$new_level2_organORlineages
  md$author_celltype <- md$new_level3_celltypes
  md$author_subtype <- md$new_level4_subtypes
  obj <- CreateSeuratObject(counts, meta.data = md, project = paste0("OMIX_", stage), min.cells = 0,
    min.features = 0)
  obj <- subset(obj, cells = colnames(obj)[obj$qc_eligible])
  stopifnot(ncol(obj) > 0, all(obj$nCount_RNA == obj$nCount_input))
  obj$percent.mt <- obj$percent_mt_native
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
}

# Resume from the saved sample annotations. Start the integration with counts only.
omix_dir <- file.path(project, "outputs/OMIX_scRNA_integration_20261016/samples")
src_objects <- list()
for (st in stages) {
  x <- readRDS(file.path(omix_dir, st, "qc_prepared.rds"))
  src_objects[[paste0("OMIX_", st)]] <- CreateSeuratObject(GetAssayData(x, assay = "RNA", layer = "counts"),
    meta.data = x[[]])
}
for (i in seq_len(nrow(samples))) {
  s <- samples[i, ]
  x <- readRDS(file.path(project, "outputs/scRNA_MET_v2/samples", s$unit, "qc_clustered.rds"))
  x <- CreateSeuratObject(GetAssayData(x, assay = "RNA", layer = "counts"), meta.data = x[[]])
  x <- RenameCells(x, new.names = paste0("LEGACY__", colnames(x)))
  x$study <- s$study
  x$age <- s$age
  x$age_num <- s$age_num
  x$unit <- s$unit
  x$sample_id <- s$unit
  src_objects[[s$unit]] <- x
}
common <- Reduce(intersect, lapply(src_objects, rownames))
stopifnot(length(common) >= 5000)

# Compare complete count vectors only for the same age and barcode across studies.  Matching a
# barcode alone is insufficient to identify a duplicate.
merged <- merge(src_objects[[1]], y = src_objects[-1], merge.data = FALSE)
md <- merged[[]]
barcode <- vapply(colnames(merged), function(s) {
  r <- regmatches(s, regexpr("[ACGT]{16}(?=(-[0-9]+)?$)", s, perl = TRUE))
  if (length(r))
    r else s
}, character(1))
groups <- split(seq_len(ncol(merged)), paste(md$age_num, barcode, sep = "__"))
groups <- groups[lengths(groups) > 1]
cts <- GetAssayData(JoinLayers(merged, assay = "RNA"), assay = "RNA", layer = "counts")[common, , drop = FALSE]
drop <- character()
for (ii in groups) {
  if (length(unique(md$study[ii])) < 2)
    next
  for (a in seq_len(length(ii) - 1)) for (b in (a + 1):length(ii)) {
    u <- ii[a]
    v <- ii[b]
    if (md$study[u] == md$study[v] || sum(cts[, u] > 0) < 100 || sum(cts[, u]) < 500)
      next
    if (isTRUE(all(cts[, u] == cts[, v]))) {
      pair <- colnames(cts)[c(u, v)]
      keep <- if (md$study[u] != "OMIX014646")
        pair[1] else pair[2]
      excluded <- setdiff(pair, keep)
      drop <- c(drop, excluded)
    }
  }
}
if (length(drop)) src_objects <- lapply(src_objects, function(x) subset(x, cells = setdiff(colnames(x),
  drop)))
rm(merged, cts, md)
gc()
omix_names <- grep("^OMIX_", names(src_objects), value = TRUE)
omix <- merge(src_objects[[omix_names[1]]], y = src_objects[omix_names[-1]], merge.data = FALSE)
parts <- c(list(OMIX014646 = omix), src_objects[setdiff(names(src_objects), omix_names)])

# Fit RPCA using the pooled OMIX study as the reference.
parts <- lapply(parts, function(x) {
  DefaultAssay(x) <- "RNA"
  if (inherits(x[["RNA"]], "Assay5"))
    x <- JoinLayers(x, assay = "RNA")
  x
})
parts <- lapply(parts, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  FindVariableFeatures(x, nfeatures = 2000, verbose = FALSE)
})
features <- SelectIntegrationFeatures(parts, nfeatures = 2000)
mincells <- min(vapply(parts, ncol, numeric(1)))
stopifnot(mincells >= 8, length(parts) >= 2)
dims <- seq_len(min(30, mincells - 2, length(features) - 1))
parts <- lapply(parts, function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  RunPCA(x, features = features, npcs = max(dims), verbose = FALSE)
})
ref <- which(names(parts) == "OMIX014646")
if (!length(ref)) ref <- which.max(vapply(parts, ncol, numeric(1)))
anchors <- FindIntegrationAnchors(parts, anchor.features = features, reduction = "rpca", dims = dims,
  reference = ref, k.anchor = min(5, mincells - 1), k.score = min(30, mincells - 1), k.filter = NA)
x <- IntegrateData(anchors, dims = dims, k.weight = min(100, mincells - 1))
DefaultAssay(x) <- "integrated"
x <- ScaleData(x, verbose = FALSE)
x <- RunPCA(x, npcs = max(dims), verbose = FALSE)
x <- FindNeighbors(x, dims = dims, verbose = FALSE)
x <- FindClusters(x, resolution = 0.5, verbose = FALSE)
x <- RunUMAP(x, dims = dims, n.neighbors = 30, verbose = FALSE)
if (inherits(x[["RNA"]], "Assay5")) x <- JoinLayers(x, assay = "RNA")
DimPlot(x, group.by = "study", raster = FALSE)
DefaultAssay(x) <- "RNA"
FeaturePlot(x, features = c("Six2", "Wnt4", "Pax8", "Epcam"), raster = FALSE)
