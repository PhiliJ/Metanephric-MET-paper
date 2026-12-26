# Integrated Multiomics Implicates SP1, SP3 and AP-1 in the Mesenchymal-to-Epithelial Transition during Nephrogenesis

Analysis scripts for the mouse and human kidney study. The five directories follow the biological analyses. Each contains the relevant data processing, statistical comparisons and plots.

For a short example, start with the [mouse atlas](01_mouse_RNA/05_atlas_and_markers.R), [RNA trajectory](01_mouse_RNA/06_monocle2.R) and [time-course plots](01_mouse_RNA/10_pseudotime_trends.R). They show how the nephron progenitor cell (NPC), pretubular aggregate (PTA) and renal vesicle (RV) populations were defined and related to an RNA-based ordering.

## Working with the scripts

This is a code-only collection curated from the study analysis. Run selected sections from this directory. The numbers give a reading order. Several scripts resume from a reviewed Seurat object, graph, score matrix or interval table. A new fit can change cluster numbers and cell order. Match cells by barcode and check the corresponding marker profiles before reusing a label map.

The scripts retain the original project-relative input names. Raw data, intermediate objects, reference files and the journal page layouts are outside this collection. The code displays individual analysis plots. Sample preparation jobs, job scheduling, parameter sweeps and the production routines for assembling the manuscript pages have been omitted.

| Variable | Required input |
| --- | --- |
| `MET_ROOT` | Study directory containing `work/` and `outputs/`. Defaults to `../..` from this directory. |
| `MET_RAW` | Source archive containing `mouse/` and `_provenance/`. Defaults to `MET_ROOT/raw`. |
| `MET_ATAC_INPUT` | Barcode-split BAMs, peaks, mm10 FASTA, blacklist and the frozen JASPAR motif file used by the footprint commands. |
| `MET_HUMAN_TFS`, `ARACNE_JAR` | Human regulator list and the ARACNe-AP Java archive. |
| `MET_CELL_LINES` | Original mK3 and mK4 assay tables with the archived figure subdirectories. |

The initial mouse sample sheet also contains prepared matrix paths. Update its `prepared_dir` values when working from another source archive. In R, evaluate the plotting expressions interactively or print the returned plots explicitly. Both shell scripts write under `results/` in the current directory.

## 1. Mouse single-cell RNA across developmental ages

**Figures 1, 2A–D, S1 and S3.** Five GEO studies (GSE104396, GSE108291, GSE149134, GSE178263 and GSE243870) and OMIX014646 contributed cells. The atlas contains 46,209 cells. The annotation display hides 148 mixed or unresolved cells. The independently clustered core contains 12,758 cells.

- [Import and RPCA](01_mouse_RNA/01_import_and_RPCA.R) reads the sample-level QC masks, compares potential duplicate barcodes across studies and integrates the initial samples in Seurat.
- [Scrublet](01_mouse_RNA/02_scrublet.py) and [decontX](01_mouse_RNA/03_decontX.R) use the 47,526-cell parent population. The analysis retains original UMI counts alongside corrected expression.
- [Harmony and Leiden](01_mouse_RNA/04_harmony_and_clustering.py) selects variable genes and calculates PCA, study correction, neighbourhoods, UMAP and cluster markers. [Atlas and marker plots](01_mouse_RNA/05_atlas_and_markers.R) applies the reviewed annotations to the stored graphs.
- [Monocle 2](01_mouse_RNA/06_monocle2.R) selects ordering genes, fits DDRTree and roots the trajectory using NPC anchor enrichment. [Single-cell ssGSEA](01_mouse_RNA/07_ssGSEA_and_dynamics.R) summarizes RNA and pathways across 50 equal-width bins. Bins 31 and 32 are omitted only in the indicated heatmaps.
- [Pseudobulk GSVA](01_mouse_RNA/08_pseudobulk_GSVA_and_GAM.R) aggregates counts by library, computes TMM-normalized log CPM and fits a change in slope and estimates smooth age trends and their derivatives. Library profiles are descriptive units. Individual animals could not be verified for every profile.
- [TF activity](01_mouse_RNA/09_TF_activity.R) uses DoRothEA and stored ARACNe regulons. [Pseudotime trends](01_mouse_RNA/10_pseudotime_trends.R) fits expression and activity separately on the same RNA clock.

## 2. Paired mouse RNA and ATAC

**Figures 2E–L, S2 and S3.** The E16.5 multiome analysis uses GSM5474448 from GSE180900. Of 7,147 paired nuclei, 7,098 are displayed in the annotated atlas and 2,222 form the WNN-selected core. The contrasts describe one library.

- [Paired QC and chromVAR](02_mouse_multiome/01_paired_QC_and_chromVAR.R) checks barcode identity, applies ATAC filters and builds the motif background on all retained nuclei.
- [RNA PCA and Leiden](02_mouse_multiome/02_RNA_PCA_and_Leiden.py) and [Seurat WNN](02_mouse_multiome/03_Seurat_WNN.R) exchange RNA PCs and the multimodal graph through saved files. The full graph uses 10 dimensions and the core uses five. Both omit the first ATAC LSI dimension.
- [RNA pseudotime](02_mouse_multiome/04_RNA_pseudotime.R) accounts for S and G2M scores. The ATAC measurements are then examined along this RNA trajectory.
- [TOBIAS and HINT](02_mouse_multiome/05_footprints.sh) starts with split BAMs. [Differential HINT](02_mouse_multiome/05b_HINT_differential.py) requires separately extracted cleavage windows. [RRA and BiGER](02_mouse_multiome/06_motif_rank_integration.R) combines the three readouts over 759 jointly scored models from a catalogue of 879.
- [Motif dynamics and tests](02_mouse_multiome/07_motif_dynamics_and_tests.R) separates within-motif heatmap scaling from native deviations used for the tests. [CellOracle](02_mouse_multiome/08_CellOracle.py) infers state-specific links. [Genomic locations](02_mouse_multiome/09_genomic_location.R) summarizes predicted sites and selected loci. A footprint alone cannot identify the bound protein.

## 3. Mouse Xenium sections

**Figures 3 and S4.** [Section analysis](03_Xenium/01_section_annotation.R) uses the E14.5 and E18.0 sections separately. The early population contains 3,348 cells. The induced group is labelled PTA/RV-like throughout.

[Target scoring](03_Xenium/02_multiome_target_scores.py) combines promoter calls with CellOracle support in the same state. The seven measured multiome programs use a shared background of 40,046 RNA-positive cells. Four cells without RNA retain their coordinates and have missing scores.

[Spatial comparisons](03_Xenium/03_paired_spatial_blocks.py) uses 18 and 28 paired blocks and tests the raw enrichment scores for 19 programs in each section, including 12 archived reference programs. [Maps and violins](03_Xenium/04_spatial_maps_and_violins.R) use standardized scores. These target scores summarize gene sets and have no signed VIPER interpretation.

## 4. Human fetal kidney

**Figures 6 and S7.** [RNA QC and RPCA](04_human_fetal_kidney/01_QC_and_RPCA.R) retains 29,683 nuclei. [Monocle 2](04_human_fetal_kidney/02_monocle2.R) fits a separate trajectory to the 9,681-nucleus core.

- [Pathways and pseudobulk](04_human_fetal_kidney/03_pathways_and_pseudobulk.R) uses the original six RNA groups and fits library-adjusted edgeR contrasts.
- The first part of [Metacells and regulons](04_human_fetal_kidney/04_metacells_and_regulons.R) prepares inputs for [ARACNe-AP](04_human_fetal_kidney/05_ARACNe.sh). The second part reads the archived consolidated networks and metacell expression objects. Adapt these paths when using a new run.
- [Expression and activity](04_human_fetal_kidney/06_expression_and_activity.R) matches the saved scores to the revised cell states by nucleus ID.
- [ATAC label transfer](04_human_fetal_kidney/07_ATAC_label_transfer.R) uses separate RNA and ATAC nuclei. Only the two supported progenitor groups enter the ATAC contrast. [Cross-species comparisons](04_human_fetal_kidney/08_cross_species_comparison.R) retains missing values for unsupported contrasts.

## 5. Cell lines

**Selected analyses for Figures 4, 5, S5 and S6.** [Expression and accessibility](05_cell_lines/01_expression_and_accessibility.R) uses archived RNA, protein, accessibility and enrichment tables. The original bulk assay models and image acquisition steps are outside the available workflow. [Promoter overlap](05_cell_lines/02_promoter_overlap_network.R) starts from prefiltered intervals for the displayed targets, reconciles genomic coordinates and collapses repeated transcript annotations before counting edges.

## Software

The R analyses use Seurat v5, Signac, chromVAR, Monocle 2, Bioconductor GSVA and edgeR, decontX, VIPER, mgcv, RobustRankAggreg, BiGER, qs, data.table, pheatmap and ggplot2. Monocle 2 requires compatible igraph graph traversal functions. The original environment included compatibility adjustments for older Monocle calls.

The Python analyses use AnnData, Scanpy, NumPy, pandas, SciPy, h5py, GSEApy and CellOracle. The RAPIDS steps require a compatible CUDA environment with CuPy and rapids-singlecell. TOBIAS, RGT-HINT and ARACNe-AP run in separate environments. The package imports and input paths at the top of each section identify the dependencies for that analysis.

