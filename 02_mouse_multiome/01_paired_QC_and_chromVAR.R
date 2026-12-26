# GSM5474448, E16.5. RNA and ATAC barcodes must refer to the same nuclei.
library(Seurat)
library(Signac)
library(GenomicRanges)
library(TFBSTools)
library(BSgenome.Mmusculus.UCSC.mm10)
library(SummarizedExperiment)
library(ggplot2)
project <- Sys.getenv("MET_ROOT", "../..")
results <- file.path(project, "outputs", "MET_activity_footprint_20261017")

raw <- Sys.getenv("MET_RAW", file.path(project, "raw"))
P <- file.path(project, "work/MET_overnight_20261015/prepared/E16_5_multiome")
fp <- file.path(raw, "mouse/GSE180900/GSM5474448_atac_fragments.tsv.gz")
rna <- Read10X(file.path(P, "RNA"), unique.features = TRUE)
atac <- Read10X(file.path(P, "ATAC"), unique.features = TRUE)
stopifnot(identical(colnames(rna), colnames(atac)), all(c("Six2", "Pax8", "Lhx1") %in% rownames(rna)))
o <- CreateSeuratObject(rna, project = "E16.5_multiome")
o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^mt-")
ranges <- StringToGRanges(rownames(atac), sep = c(":", "-"))
style <- if (any(grepl("^chr", as.character(seqnames(ranges))))) "chr" else "bare"
f <- CreateFragmentObject(fp, cells = setNames(colnames(o), colnames(o)), validate.fragments = TRUE)
ref <- file.path(project, "work/CRA009766_ATAC/reference")
g <- read.delim(file.path(ref, "genes.tsv"))
tss <- read.delim(file.path(ref, "tss.tsv"))
prefix <- if (style == "chr") "chr" else ""
annotation <- GRanges(paste0(prefix, sub("^chr", "", g$chrom)), IRanges(g$start, g$end), strand = g$strand,
  gene_id = g$gene_id, gene_name = g$gene_name, gene_biotype = g$gene_biotype, type = "gene", tx_id = g$gene_id)
starts <- GRanges(paste0(prefix, sub("^chr", "", tss$chrom)), IRanges(tss$position, tss$position),
  strand = tss$strand)
o[["ATAC"]] <- CreateChromatinAssay(atac, ranges = ranges, fragments = f, annotation = annotation)
DefaultAssay(o) <- "ATAC"
o <- NucleosomeSignal(o)
o <- TSSEnrichment(o, tss.positions = starts, fast = TRUE)
cf <- CountFragments(fp, cells = colnames(o))
stopifnot(all(c("CB", "frequency_count") %in% names(cf)))
o$unique_fragments <- cf$frequency_count[match(colnames(o), cf$CB)]
md <- o[[]]
keep <- md$TSS.enrichment >= 4 & md$unique_fragments > 1000 & md$unique_fragments < 1e+05
keep[is.na(keep)] <- FALSE
md$pass_original_ATAC_QC <- keep
# Low RNA complexity was flagged separately. The original ArchR calls were unavailable.
ggplot(md, aes(unique_fragments, TSS.enrichment, colour = pass_original_ATAC_QC)) + geom_point(size = 0.4) +
  scale_x_log10() + theme_classic()
o <- subset(o, cells = rownames(md)[keep])
stopifnot(ncol(o) == 7147)
o <- RunTFIDF(o)
o <- FindTopFeatures(o, min.cutoff = "q0")
o <- RunSVD(o, n = 30)

# Compute the accessibility background on the full cohort before selecting nephron states.
set.seed(20261017)
gr <- granges(o[["ATAC"]])
seqlevelsStyle(gr) <- "UCSC"
o[["ATAC"]]@ranges <- gr
standard <- paste0("chr", c(1:19, "X", "Y"))
valid <- as.character(seqnames(gr)) %in% standard & width(gr) >= 20 & width(gr) <= 10000
o[["ATAC"]] <- subset(o[["ATAC"]], features = rownames(o[["ATAC"]])[valid])
gr <- granges(o[["ATAC"]])
stopifnot(all(as.character(seqnames(gr)) %in% seqnames(BSgenome.Mmusculus.UCSC.mm10)))
jaspar_db <- file.path(raw, "_provenance/JASPAR2024_sqlite_20261017/JASPAR2024.sqlite")
pfm <- getMatrixSet(jaspar_db, opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
o <- AddMotifs(o, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pfm, verbose = TRUE)
se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = GetAssayData(o, assay = "ATAC",
  layer = "counts")), rowRanges = granges(o[["ATAC"]]))
# chromVAR requires observed fragments in every background peak. Empty peaks are retained in the
# source ATAC matrix but cannot define an accessibility background.
observed <- Matrix::rowSums(SummarizedExperiment::assay(se)) > 0
se <- se[observed, ]
se <- chromVAR::addGCBias(se, genome = BSgenome.Mmusculus.UCSC.mm10)
annotations <- GetMotifData(o, slot = "data")[observed, , drop = FALSE]
informative <- Matrix::colSums(annotations) > 0
annotations <- annotations[, informative, drop = FALSE]
background <- chromVAR::getBackgroundPeaks(se, niterations = 50)
deviation <- chromVAR::computeDeviations(object = se, annotations = annotations, background_peaks = background)
o[["chromvar"]] <- CreateAssayObject(data = chromVAR::deviationScores(deviation))
stopifnot(nrow(o[["chromvar"]]) == 879)
