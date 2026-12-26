# Human RNA and ATAC were measured in different nuclei. Transfer labels by library.
library(Seurat)
library(Signac)
library(qs)
library(data.table)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
human <- file.path(project, "outputs", "human_MET_night_20261025")

base <- file.path(project, "outputs/MET_crossspecies_validation_20261021/02_human_fetal/ATAC_gene_activity")
ref <- qread(file.path(human, "18_fetal_ATAC_resolution_then_mouse879_20261029/reference/QC_whole_kidney_native_anchor_reference.qs"))
set.seed(20261029)
AXES <- c("uninducedNPC", "inducedNPC", "epithelializing_nephron")
predictions <- list()
for (g in paste0("GSM", 7337007:7337015)) {
  q <- qread(file.path(base, g, "native_gene_activity_with_QC_metadata_and_original_LSI_embeddings.qs"))
  features <- intersect(VariableFeatures(ref), rownames(q[["ACTIVITY"]]))
  DefaultAssay(ref) <- "RNA"
  DefaultAssay(q) <- "ACTIVITY"
  ids <- colnames(q)
  anchors <- FindTransferAnchors(reference = ref, query = q, normalization.method = "LogNormalize",
    reference.assay = "RNA", query.assay = "ACTIVITY", reduction = "cca", features = features,
    scale = TRUE, npcs = 30, dims = 1:30, k.anchor = 5, k.filter = NA, k.score = 30, max.features = 200,
    nn.method = "annoy", n.trees = 50, eps = 0, approx.pca = TRUE, verbose = TRUE)
  labels <- setNames(as.character(ref$reference_label), colnames(ref))
  pred <- TransferData(anchorset = anchors, refdata = labels, weight.reduction = q[["lsi"]], dims = 2:30,
    k.weight = 50, sd.weight = 1, eps = 0, n.trees = 50, verbose = TRUE)
  sn <- setdiff(grep("^prediction.score.", colnames(pred), value = TRUE), "prediction.score.max")
  scores <- as.matrix(pred[, sn, drop = FALSE])
  colnames(scores) <- sub("^prediction.score.", "", sn)
  stopifnot(all(c("uninducedNPC", "inducedNPC", "E711_less_patterned_candidate", "E796_regionalized_boundary") %in%
    colnames(scores)))
  axis <- cbind(scores[, "uninducedNPC"], scores[, "inducedNPC"], scores[, "E711_less_patterned_candidate"] +
    scores[, "E796_regionalized_boundary"], rowSums(scores[, !colnames(scores) %in% c("uninducedNPC",
    "inducedNPC", "E711_less_patterned_candidate", "E796_regionalized_boundary"), drop = FALSE]))
  colnames(axis) <- c(AXES, "Outside_core")
  rownames(axis) <- ids
  stopifnot(all(is.finite(axis)), all(abs(rowSums(axis) - 1) < 1e-08 | rowSums(axis) == 0))
  margin <- function(m) apply(m, 1, function(z) {
    s <- sort(z, decreasing = TRUE)
    s[1] - s[2]
  })
  best <- colnames(axis)[max.col(axis, ties.method = "first")]
  support <- apply(axis, 1, max)
  fine <- as.character(pred$predicted.id)
  md <- q@meta.data
  md$cell_id <- ids
  md$GSM <- g
  md$analysis_group <- best
  md$reference_MET_support <- support
  md$reference_MET_margin <- margin(axis)
  md$reference_fine_label <- fine
  md$reference_fine_support <- pred$prediction.score.max
  md$reference_fine_margin <- margin(scores)
  md$MET_primary_included <- best %in% AXES & support >= 0.8 & md$reference_MET_margin >= 0.2
  predictions[[g]] <- md
}
p <- rbindlist(predictions, fill = TRUE)
print(p[MET_primary_included == TRUE, .N, by = analysis_group])

# The epithelial predictions did not pass the subsequent identity and sample-size review.  Plot
# all 79,195 nuclei on the archived ATAC embedding.
co <- as.data.table(qread(file.path(project, "work/Figure6_human_20261117/data/ATAC.qs"))$ATAC_coords)
stopifnot(nrow(co) == 79195, !anyDuplicated(co$cell))
co[, GSM := sub("#.*", "", cell)]
set.seed(20261029)
co <- co[sample.int(.N)]
ggplot(co, aes(x, y, colour = GSM)) + geom_point(size = 0.25) + coord_equal() + theme_void()
ggplot(co[order(mapped != "Other / uncertain")], aes(x, y, colour = mapped)) + geom_point(size = 0.25) +
  coord_equal() + theme_void()

# Compare the two supported states using the original 56 chromVAR models.
dir <- file.path(human, "19_fetal_ATAC_only_and_MT_fallback_20261029/05_final_ATAC_comparison")
md <- fread(file.path(dir, "all79195_final_strict_MT_selection_and_uncertainty.csv"))
stopifnot(nrow(md) == 79195, sum(md$strict_RNA_label == "uninducedNPC", na.rm = TRUE) == 5576, sum(md$strict_RNA_label ==
  "inducedNPC", na.rm = TRUE) == 532)
means <- fread(file.path(dir, "all56_all9_library_strict_MT_native_chromVAR_means.csv"))
pairs <- dcast(means, GSM + motif_ID ~ group, value.var = "mean_native_z")
pairs[, delta := inducedNPC - uninducedNPC]
pairs[, average := mean(delta, na.rm = TRUE), by = motif_ID]
ggplot(pairs, aes(delta, motif_ID)) + geom_point(aes(colour = GSM)) + geom_point(aes(x = average),
  shape = 18) + geom_vline(xintercept = 0, linetype = 2) + theme_classic() + labs(x = "Mean chromVAR difference (PTA minus NPC)",
  y = "Motif")
