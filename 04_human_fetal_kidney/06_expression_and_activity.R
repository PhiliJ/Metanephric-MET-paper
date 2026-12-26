# Figures 6D–F and S7C. Match the fixed trajectory and score columns by nucleus ID.
library(qs)
library(data.table)
library(pheatmap)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
human <- file.path(project, "outputs", "human_MET_night_20261025")

dir <- file.path(project, "work/Figure6_human_20261117/data")
x <- qread(file.path(dir, "core_RNA.qs"))
time <- qread(file.path(dir, "clock.qs"))$time
# The final six include FGFR2 and WNT. Read the original ssGSEA matrix before subsetting.
terms <- c("REACTOME_FGFR2_LIGAND_BINDING_AND_ACTIVATION", "PID_WNT_SIGNALING_PATHWAY", "GOBP_EPITHELIAL_CELL_CELL_ADHESION",
  "GOBP_TIGHT_JUNCTION_ASSEMBLY", "HALLMARK_APICAL_JUNCTION", "HALLMARK_NOTCH_SIGNALING")
scores <- qread(file.path(human, "14_fetal_new_core_downstream_20261028/04_ssGSEA/fetal/all_eligible_human_program_singlecell_scores.qs"),
  nthreads = 4)$scores
stopifnot(all(terms %in% rownames(scores)), setequal(colnames(scores), x$metadata$cell))
pathways <- t(scale(t(scores[terms, x$metadata$cell])))
rm(scores)
native <- qread(file.path(human, "14_fetal_new_core_downstream_20261028/06_ARACNe_VIPER/fetal/all_eligible_TF_VIPER_metaVIPER_scores.qs"))
md <- x$metadata
ids <- md$cell
pt <- time$pseudotime[match(ids, time$cell)]
bin <- cut(pt, seq(0, max(pt), length.out = 51), include.lowest = TRUE, labels = FALSE)
stopifnot(length(ids) == 9681, !anyNA(bin), all(ids %in% colnames(native$metaVIPER)))
states <- c("uninducedNPC", "inducedNPC", "epithelializing nephron")
tf <- intersect(c("SP1", "SP3", "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF3", "BATF",
  "JDP2", "SIX2", "PAX8", "LHX1", "HNF1B", "OVOL2", "GRHL2"), rownames(native$metaVIPER))
activity <- native$metaVIPER[tf, ids, drop = FALSE]
markers <- c("SIX2", "CITED1", "EYA1", "SALL1", "OSR1", "WT1", "WNT4", "PAX8", "LHX1", "LEF1", "HNF1B",
  "JAG1", "CDH6")
rna <- x$RNA[markers, ids, drop = FALSE]
rna_avg <- sapply(1:50, function(k) rowMeans(rna[, bin == k]))
path_avg <- sapply(1:50, function(k) rowMeans(pathways[, ids[bin == k], drop = FALSE]))
act_avg <- sapply(1:50, function(k) rowMeans(activity[, bin == k]))
state_avg <- sapply(states, function(s) rowMeans(activity[, md$core_celltype == s]))
# Standardize RNA and activity after averaging. The pathway scores already use the full cohort.
pheatmap(rbind(t(scale(t(rna_avg))), path_avg), cluster_rows = FALSE, cluster_cols = FALSE)
shown <- c("SP1", "SP3", "JUN", "JUND", "FOS", "FOSB", "FOSL2", "SIX2", "PAX8", "LHX1", "HNF1B")
pheatmap(t(scale(t(state_avg[shown, ]))), cluster_rows = FALSE, cluster_cols = FALSE)
pheatmap(t(scale(t(act_avg[shown, ]))), cluster_rows = FALSE, cluster_cols = FALSE)

# Give each eligible library the same weight. Several libraries may come from one donor.
means <- list()
for (lib in unique(md$GSM)) {
  for (s in states) {
    idx <- which(md$GSM == lib & md$core_celltype == s)
    if (length(idx) < 20)
      next
    means[[length(means) + 1]] <- data.table(GSM = lib, state = s, TF = tf, value = rowMeans(activity[,
      idx, drop = FALSE]))
  }
}
w <- dcast(rbindlist(means), GSM + TF ~ state, value.var = "value")
w[, NPC_to_PTA := inducedNPC - uninducedNPC]
w[, PTA_to_E := `epithelializing nephron` - inducedNPC]
w[, NPC_to_E := `epithelializing nephron` - uninducedNPC]
delta <- melt(w, id.vars = c("GSM", "TF"), measure.vars = c("NPC_to_PTA", "PTA_to_E", "NPC_to_E"))
ggplot(delta, aes(value, TF)) + geom_vline(xintercept = 0, linetype = 2) + geom_point(aes(colour = GSM)) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, orientation = "y") + facet_wrap(~variable) +
  theme_classic() + labs(x = "Change in metaVIPER activity")
