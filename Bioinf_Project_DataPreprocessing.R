# =============================================================================
# BIOINFORMATICS PROJECT: SINGLE-CELL DATA PREPROCESSING
# Stroke (GSE174574) + Alzheimer's Disease (GSE98969)
# =============================================================================
#
# SECTIONS:
#   1. Data Loading
#   2. Gene Symbol Harmonization
#   3. Quality Control
#   4. Normalization, Feature Selection & Scaling
#   5. Dimensional Reduction & Clustering
#   6. Cell Type Annotation (Stroke: Azimuth | AD: SingleR)
#   7. Track 1: All-Cell Analysis (Stroke pseudobulk, DESeq2, Figures 3, 6A)
#   8. AD: Cell Type Annotation & Visualizations
#   9. Track 2: Microglia-Only Analysis (Stroke + AD)
#  10. Downstream Analyses (enrichment, PPI, TF annotation, Figures 4, 5, 6B)
#  EXPLORATORY: E1–E4 (data-driven figures for Healthy vs Stroke discovery)
#
# =============================================================================
# LIBRARIES AND PACKAGE INSTALLATION
# =============================================================================
# Run once to install missing packages:
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(c("SingleR", "celldex", "DESeq2", "clusterProfiler",
    "enrichplot", "org.Mm.eg.db", "ReactomePA", "STRINGdb"))
  install.packages(c("pheatmap", "igraph", "ggraph"))  # enrichR optional for web enrichment
# Azimuth reference: https://zenodo.org/record/4546935 (download ref.Rds, idx.annoy)

library(Seurat)          # Single-cell analysis: QC, normalization, clustering, UMAP
library(Azimuth)         # Reference-based cell type annotation (stroke: mouse motor cortex)
library(dplyr)           # Data manipulation (mutate, group_by, filter, etc.)
library(data.table)      # Fast file I/O (fread for AD count matrices)
library(R.utils)         # Utilities
library(tidyverse)        # ggplot2, tidyr, etc.
library(harmony)          # Batch correction for AD (plate effects)
library(patchwork)        # Combining plots (e.g., p1 + p2)
library(SingleR)          # Reference-based annotation (AD: ImmGen)
library(celldex)          # ImmGenData reference for SingleR
library(ggplot2)          # Plotting (used by Seurat, patchwork)
library(DESeq2)           # Pseudobulk differential expression (Track 1)
library(pheatmap)         # Heatmaps (Figure 3)
library(clusterProfiler)  # GO, KEGG enrichment; bitr (gene ID conversion)
library(enrichplot)      # Bar/dot plots for enrichment results
library(org.Mm.eg.db)    # Mouse gene annotation (Entrez, GO, etc.)
library(ReactomePA)       # Reactome pathway enrichment
library(STRINGdb)         # Protein-protein interaction network
library(igraph)           # Network analysis and plotting (PPI)
library(ggraph)           # ggplot2-style network plots (optional)

# =============================================================================
# 1. DATA LOADING
# =============================================================================

# ---- 1.1 Stroke (GSE174574) ----
# 10x-style Matrix Market format; 6 samples (3 sham, 3 MCAO)
data_path <- "C:\\Users\\chorc\\Project\\GSE174574_Extracted\\"
samples <- c("sham1", "sham2", "sham3", "MCAO1", "MCAO2", "MCAO3")
seurat_list <- list()

for (s in samples) {
  mtx <- list.files(data_path, pattern = paste0(s, "_matrix.mtx.gz"), full.names = TRUE)
  cells <- list.files(data_path, pattern = paste0(s, "_barcodes.tsv.gz"), full.names = TRUE)
  features <- list.files(data_path, pattern = paste0(s, "_genes.tsv.gz"), full.names = TRUE)
  counts <- ReadMtx(mtx = mtx, cells = cells, features = features, feature.column = 2)
  obj <- CreateSeuratObject(counts = counts, project = s)
  obj$condition <- if (grepl("sham", s)) "Healthy" else "Stroke"
  seurat_list[[s]] <- obj
}

stroke_merged <- merge(seurat_list[[1]], y = seurat_list[2:length(seurat_list)], add.cell.ids = samples)
table(stroke_merged$condition)


# ---- 1.2 Alzheimer's (GSE98969) ----
# MARS-seq: one count file per plate (384-well); design file has one row per cell.
# Count matrix: genes (rows) x cells (columns). Columns match design rows by position.
design_path <- "C:\\Users\\chorc\\Project\\GSE98969_experimental_design_f.txt\\GSE98969_experimental_design_f.txt"
extracted_folder <- "C:/Users/chorc/Project/GSE98969_Extracted"

design_df <- read.table(design_path, skip = 17, header = TRUE, sep = "\t",
                        stringsAsFactors = FALSE, fill = TRUE, check.names = FALSE)
stopifnot("Design needs Amp_batch_ID, Well_ID, Mouse_ID" =
          all(c("Amp_batch_ID", "Well_ID", "Mouse_ID") %in% colnames(design_df)))

all_files <- list.files(path = extracted_folder, pattern = "\\.txt\\.gz$", recursive = TRUE, full.names = TRUE)
if (length(all_files) == 0) all_files <- list.files(path = extracted_folder, pattern = "\\.txt$", recursive = TRUE, full.names = TRUE)
stopifnot("No count files found" = length(all_files) > 0)

seurat_list <- list()
for (file_path in all_files) {
  plate_id <- sub(".*(AB[0-9]+).*", "\\1", basename(file_path))
  if (!grepl("^AB[0-9]+$", plate_id)) plate_id <- sub("\\.[^.]+(\\.gz)?$", "", basename(file_path))

  counts <- fread(file_path, data.table = FALSE)
  genes <- counts[[1]]
  counts <- as.matrix(counts[, -1, drop = FALSE])
  rownames(counts) <- genes

  plate_design <- design_df[design_df$Amp_batch_ID == plate_id, ]
  n_cells <- ncol(counts)
  n_design <- nrow(plate_design)
  # Match by position: column i = design row i (standard for MARS-seq plate layout)
  if (n_design == 0) {
    cell_ids <- paste0(plate_id, "_cell", seq_len(n_cells))
    genotype <- rep("Unknown", n_cells)
  } else if (n_cells == n_design) {
    cell_ids <- paste0(plate_id, "_", plate_design$Well_ID)
    genotype <- plate_design$Mouse_ID
    genotype[is.na(genotype)] <- plate_design$Mouse_ID[1]
  } else {
    cell_ids <- paste0(plate_id, "_cell", seq_len(n_cells))
    geno1 <- plate_design$Mouse_ID[1]
    genotype <- rep(if (is.na(geno1) || geno1 == "") "Unknown" else geno1, n_cells)
  }
  colnames(counts) <- cell_ids

  obj <- CreateSeuratObject(counts = counts, project = plate_id)
  obj$Well_ID <- if (n_design > 0 && n_cells == n_design) plate_design$Well_ID else NA
  obj$genotype <- genotype
  if ("Batch_desc" %in% colnames(design_df) && n_design > 0 && n_cells == n_design)
    obj$description <- plate_design$Batch_desc
  seurat_list[[plate_id]] <- obj
}

ad_master <- if (length(seurat_list) == 1) seurat_list[[1]] else
  merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = NULL, merge.data = TRUE)
table(ad_master$genotype)


# ---- 1.3 Save raw objects (pre-QC) ----
saveRDS(stroke_merged, file = "C:\\Users\\chorc\\Project\\stroke_data_unclean.RDS")
saveRDS(ad_master, file = "C:\\Users\\chorc\\Project\\AD_data_unclean.RDS")


#stroke_merged <- readRDS("C:\\Users\\chorc\\Project\\stroke_data_unclean.RDS")
#ad_master <- readRDS("C:\\Users\\chorc\\Project\\AD_data_unclean.RDS")


# =============================================================================
# 2. GENE SYMBOL HARMONIZATION
# =============================================================================
# Sentence-case (e.g. P2RY12 -> P2ry12, MT-ND1 -> Mt-Nd1) for consistent
# QC, integration, and DE across datasets. Duplicate symbols aggregated by sum.
sentence_case_symbol <- function(x) {
  if (is.na(x) || x == "") return(x)
  parts <- strsplit(x, "[-_]")[[1]]
  if (length(parts) == 0) return(x)
  sep <- if (grepl("_", x)) "_" else "-"
  if (length(parts) == 1) sep <- ""
  parts <- vapply(parts, function(p) {
    if (nchar(p) == 0) return(p)
    paste0(toupper(substring(p, 1, 1)), tolower(substring(p, 2, nchar(p))))
  }, character(1))
  paste(parts, collapse = sep)
}

harmonize_seurat_genes <- function(obj) {
  if (length(Layers(obj[["RNA"]])) > 2) obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  old_genes <- rownames(obj)
  new_genes <- vapply(old_genes, sentence_case_symbol, character(1))
  counts <- LayerData(obj, layer = "counts")
  if (any(duplicated(new_genes))) {
    dupes <- unique(new_genes[duplicated(new_genes)])
    message("Harmonization created ", length(dupes), " duplicate symbol(s); aggregating: ", paste(head(dupes, 5), collapse = ", "), if (length(dupes) > 5) " ..." else "")
    uniq_genes <- unique(new_genes)
    M <- Matrix::sparseMatrix(i = seq_along(new_genes), j = match(new_genes, uniq_genes), x = 1,
                             dims = c(length(new_genes), length(uniq_genes)))
    counts_new <- as(Matrix::t(M) %*% counts, "CsparseMatrix")
    rownames(counts_new) <- uniq_genes
    colnames(counts_new) <- colnames(counts)
  } else {
    rownames(counts) <- new_genes
    counts_new <- counts
  }
  CreateSeuratObject(counts = counts_new, meta.data = obj[[]])
}

stroke_merged <- harmonize_seurat_genes(stroke_merged)
ad_master <- harmonize_seurat_genes(ad_master)
message("Gene symbol harmonization applied to stroke and AD.")


# =============================================================================
# 3. QUALITY CONTROL
# =============================================================================
# Metrics: nFeature_RNA, nCount_RNA, percent.mt
# Low values = empty droplets/dying; high values = possible doublets

# ---- 3.1 Stroke QC ----
#Gene and cell count range 
range(stroke_merged$nFeature_RNA)
range(stroke_merged$nCount_RNA)

#mt percent
#grep("[Mm][Tt]", rownames(stroke_merged), value = TRUE)[1:30]
stroke_merged <- PercentageFeatureSet(stroke_merged, pattern = "^Mt-", col.name = "percent.mt")
range(stroke_merged$percent.mt)

#Visualizing dataset
VlnPlot(stroke_merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(stroke_merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, group.by = "condition")

plot(stroke_merged$nCount_RNA, stroke_merged$percent.mt, pch = 16, cex = 0.3, col = rgb(0,0,1,0.3),
     xlab = "Total counts", ylab = "% Mitochondrial", main = "Stroke: mt% vs counts")
abline(h = c(5, 10), col = c("green", "red"), lty = 2)
legend("topright", legend = c("5% cutoff", "10% cutoff"), col = c("green", "red"), lty = 2, lwd = 1)

#quantile(stroke_merged$percent.mt, probs = c(0.5, 0.9, 0.95, 0.99))
#n_total <- ncol(stroke_merged)
#n_remove_5 <- sum(stroke_merged$percent.mt > 5)
#n_remove_10 <- sum(stroke_merged$percent.mt > 10)
#message("Stroke: ", n_total, " total cells | Removed at 5%%: ", n_remove_5, " (", round(100*n_remove_5/n_total, 1), "%) | Removed at 10%%: ", n_remove_10, " (", round(100*n_remove_10/n_total, 1), "%)")

#Filtering data set by gene and cell count, and mt percent
mt_threshold_stroke <- 10
stroke_filtered <- subset(stroke_merged, subset = nFeature_RNA < 4000 & nCount_RNA < 20000 & percent.mt < mt_threshold_stroke)
VlnPlot(stroke_filtered, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(stroke_filtered, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, group.by = "condition")
stroke_merged <- stroke_filtered


# ---- 3.2 AD QC ----
# AD dataset has no mitochondrial reads (excluded in original processing); QC uses nFeature + nCount only
range(ad_master$nFeature_RNA)
range(ad_master$nCount_RNA)
if ("genotype" %in% colnames(ad_master[[]])) ad_master$genotype[is.na(ad_master$genotype)] <- "Unknown"

ad_master$condition <- dplyr::case_when(
  ad_master$genotype == "C57BL/6" ~ "Healthy (WT)",
  ad_master$genotype == "5XFAD" ~ "Diseased (AD)",
  ad_master$genotype %in% c("Trem2KO", "Trem2KO_5XFAD", "SOD1") ~ "Experimental conditions",
  TRUE ~ "Other"
)
table(ad_master$condition)

VlnPlot(ad_master, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2)
VlnPlot(ad_master, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "genotype")
VlnPlot(ad_master, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "condition")


# WT vs AD only (using condition)
ad_master_subset <- subset(ad_master, subset = condition %in% c("Healthy (WT)", "Diseased (AD)"))
ad_master_subset$condition <- factor(ad_master_subset$condition, levels = c("Healthy (WT)", "Diseased (AD)"))
VlnPlot(ad_master_subset, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "condition")


#Filtering data set by gene and cell count
ad_filtered <- subset(ad_master, subset = nFeature_RNA < 3000 & nCount_RNA < 10000)
ad_subset_filtered <- subset(ad_master_subset, subset = nFeature_RNA < 3000 & nCount_RNA < 10000)

VlnPlot(ad_filtered, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "condition")
VlnPlot(ad_subset_filtered, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "condition")

ad_master <- ad_filtered
ad_master_subset <- ad_subset_filtered


# ---- 3.3 Save QC-filtered objects ----
saveRDS(stroke_merged, file = "C:\\Users\\chorc\\Project\\stroke_data_filtered.RDS")
saveRDS(ad_master, file = "C:\\Users\\chorc\\Project\\AD_data_filtered.RDS")
saveRDS(ad_master_subset, file = "C:\\Users\\chorc\\Project\\AD_data_subset_filtered.RDS")


# =============================================================================
# 4. NORMALIZATION, FEATURE SELECTION & SCALING
# =============================================================================
# LogNorm (sf=10000) -> JoinLayers -> FindVariableFeatures (vst, 2000) -> ScaleData

# ---- 4.1 Stroke ----
stroke_merged <- NormalizeData(stroke_merged, normalization.method = "LogNormalize", scale.factor = 10000)
stroke_merged[["RNA"]] <- JoinLayers(stroke_merged[["RNA"]])
stroke_merged <- FindVariableFeatures(stroke_merged, selection.method = "vst", nfeatures = 2000)
VariableFeatures(stroke_merged)[1:10]
VlnPlot(stroke_merged, features = VariableFeatures(stroke_merged)[1:6], group.by = "condition")
VariableFeaturePlot(stroke_merged)
stroke_merged <- ScaleData(stroke_merged)
saveRDS(stroke_merged, file = "C:\\Users\\chorc\\Project\\stroke_data_normalized.RDS")

# ---- 4.2 AD ----
#all conditions
ad_master <- NormalizeData(ad_master, normalization.method = "LogNormalize", scale.factor = 10000)
if (length(Layers(ad_master[["RNA"]])) > 2) ad_master[["RNA"]] <- JoinLayers(ad_master[["RNA"]])
ad_master <- FindVariableFeatures(ad_master, selection.method = "vst", nfeatures = 2000)

VariableFeatures(ad_master)[1:10]
VlnPlot(ad_master, features = VariableFeatures(ad_master)[1:6], group.by = "condition")
VlnPlot(ad_master, features = VariableFeatures(ad_master)[1:6], group.by = "genotype")
VariableFeaturePlot(ad_master)

ad_master <- ScaleData(ad_master)
saveRDS(ad_master, file = "C:\\Users\\chorc\\Project\\AD_data_normalized.RDS")


#only AD and Wild Type
ad_master_subset <- NormalizeData(ad_master_subset, normalization.method = "LogNormalize", scale.factor = 10000)
if (length(Layers(ad_master_subset[["RNA"]])) > 2) ad_master_subset[["RNA"]] <- JoinLayers(ad_master_subset[["RNA"]])
ad_master_subset <- FindVariableFeatures(ad_master_subset, selection.method = "vst", nfeatures = 2000)

VariableFeatures(ad_master_subset)[1:10]
VlnPlot(ad_master_subset, features = VariableFeatures(ad_master_subset)[1:6], group.by = "condition")
#VlnPlot(ad_master_subset, features = VariableFeatures(ad_master_subset)[1:6], group.by = "genotype")
VariableFeaturePlot(ad_master_subset)

ad_master_subset <- ScaleData(ad_master_subset)
saveRDS(ad_master_subset, file = "C:\\Users\\chorc\\Project\\AD_data_subset_normalized.RDS")

# =============================================================================
# 5. DIMENSIONAL REDUCTION & CLUSTERING 
# =============================================================================


# ---- 5.1 Stroke ----
stroke_merged <- RunPCA(stroke_merged)
#skippping harmony data integration because samples mix within clusters

DimPlot(stroke_merged, reduction = "pca", dims = c(1, 2))
DimPlot(stroke_merged, reduction = "pca", dims = c(1, 2), group.by = "condition")
DimPlot(stroke_merged, reduction = "pca", dims = c(1, 2), group.by = "condition", split.by = "condition")
#ElbowPlot(stroke_merged)
ElbowPlot(stroke_merged, ndims = 50, reduction = "pca")
stroke_merged <- FindNeighbors(stroke_merged, dims = 1:20)
#stroke_merged <- FindClusters(stroke_merged, resolution = 0.1)
stroke_merged <- FindClusters(stroke_merged, resolution = 0.3)
stroke_merged <- RunUMAP(stroke_merged, dims = 1:20)
DimPlot(stroke_merged, reduction = "umap", label = TRUE, repel = TRUE, split.by = "condition")


# ---- 5.2 AD ----
#all conditions
ad_master <- RunPCA(ad_master)
#DimPlot(ad_master, reduction = "pca", dims = c(1, 2))
#DimPlot(ad_master, reduction = "pca", dims = c(1, 2), group.by = "condition")
#DimPlot(ad_master, reduction = "pca", dims = c(1, 2), group.by = "condition", split.by = "condition")
#ElbowPlot(stroke_merged)

ElbowPlot(ad_master, ndims = 50, reduction = "pca")
ad_master <- FindNeighbors(ad_master, dims = 1:15)
ad_master <- FindClusters(ad_master, resolution = 0.3)
ad_master <- RunUMAP(ad_master, dims = 1:15)
DimPlot(ad_master, reduction = "umap", label = TRUE, repel = TRUE, split.by = "condition")


#only AD and Wild Type
ad_master_subset <- RunPCA(ad_master_subset)
DimPlot(ad_master_subset, reduction = "pca", dims = c(1, 2), group.by = "condition", split.by = "condition")
ElbowPlot(ad_master_subset, ndims = 50, reduction = "pca")
ad_master_subset <- FindNeighbors(ad_master_subset, dims = 1:15)
ad_master_subset <- FindClusters(ad_master_subset, resolution = 0.3)
ad_master_subset <- RunUMAP(ad_master_subset, dims = 1:15)
DimPlot(ad_master_subset, reduction = "umap", label = TRUE, repel = TRUE, split.by = "condition")


# ---- 5.3 AD with Harmony ----
#running with harmony to control for batch / plate effects
#reset suerat object
ad_master <- readRDS("C:\\Users\\chorc\\Project\\AD_data_normalized.RDS")
ad_master <- RunPCA(ad_master)
ad_master <- RunHarmony(ad_master, group.by.vars = 'orig.ident')
ad_master <- RunUMAP(ad_master, reduction = 'harmony', dims = 1:15)
ad_master <- FindNeighbors(ad_master, reduction = 'harmony', dims = 1:15)
ad_master <- FindClusters(ad_master)
DimPlot(ad_master, group.by = c('orig.ident', "seurat_clusters"), ncol = 2)
DimPlot(ad_master, group.by = c('condition', "seurat_clusters"), ncol = 2)


#running with harmony to control for batch / plate effects
#reset suerat object
ad_master_subset <- readRDS("C:\\Users\\chorc\\Project\\AD_data_subset_normalized.RDS")
ad_master_subset <- RunPCA(ad_master_subset)
ad_master_subset <- RunHarmony(ad_master_subset, group.by.vars = 'orig.ident')
ad_master_subset <- RunUMAP(ad_master_subset, reduction = 'harmony', dims = 1:15)
ad_master_subset <- FindNeighbors(ad_master_subset, reduction = 'harmony', dims = 1:15)
ad_master_subset <- FindClusters(ad_master_subset)
DimPlot(ad_master_subset, group.by = c('orig.ident', "seurat_clusters"), ncol = 2)
DimPlot(ad_master_subset, group.by = c('condition', "seurat_clusters"), ncol = 2)

saveRDS(stroke_merged, file = "C:\\Users\\chorc\\Project\\stroke_data_step5.RDS")
saveRDS(ad_master, file = "C:\\Users\\chorc\\Project\\AD_data_step5_harmony.RDS")
saveRDS(ad_master_subset, file = "C:\\Users\\chorc\\Project\\AD_data_step5_harmony_subset.RDS")

# =============================================================================
# 6. CELL TYPE ANNOTATION
# =============================================================================
# Stroke: Azimuth with mouse motor cortex reference (whole-brain compatible)
# AD: SingleR with ImmGen reference (immune-enriched dataset)
# Reference: https://satijalab.github.io/azimuth/articles/run_azimuth_tutorial.html

# ---- 6.1 Stroke: Azimuth (Mouse Motor Cortex) ----
# Reference files (ref.Rds, idx.annoy) from Zenodo record 4546935
stroke_merged <- RunAzimuth(stroke_merged, reference = "C:/Users/chorc/Project/mouse_motor_ref")
saveRDS(stroke_merged, file = "C:\\Users\\chorc\\Project\\stroke_data_azimuth.RDS")
stroke_merged <- NormalizeData(stroke_merged)  # Azimuth normalizes internally but does not return it



# ---- 6.2 Stroke: Cell type counts and proportions (Figure 2) ----
table(stroke_merged$predicted.subclass, stroke_merged$condition)
stroke_prop_margin2 <- prop.table(table(stroke_merged$predicted.subclass, stroke_merged$condition), margin = 2)
stroke_prop_margin1 <- prop.table(table(stroke_merged$condition, stroke_merged$predicted.subclass), margin = 1)

props_df <- as.data.frame(stroke_prop_margin2 * 100)
names(props_df) <- c("cell_type", "condition", "pct")
ggplot(props_df, aes(x = condition, y = pct, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Condition", y = "Proportion (%)", fill = "Cell Type", title = "Figure 2: Stroke cell type proportions")

# ---- 6.3 Stroke: Azimuth validation visualizations ----
# Broad (predicted.subclass) and fine (predicted.cluster) cell types
p1 <- DimPlot(stroke_merged, group.by = "predicted.subclass", label = TRUE, label.size = 3) + NoLegend()
p2 <- DimPlot(stroke_merged, group.by = "condition")
p1 + p2
DimPlot(stroke_merged, group.by = "predicted.subclass", split.by = "condition")
DimPlot(stroke_merged, group.by = "predicted.cluster", split.by = "condition")
VlnPlot(stroke_merged, features = "mapping.score", group.by = "predicted.subclass") + NoLegend()

# Canonical markers (microglia: P2ry12, Tmem119; astro: Gfap; neurons: Snap25)
FeaturePlot(stroke_merged, features = c("P2ry12", "Tmem119", "Gfap", "Snap25", "Mog"), cols = c("lightgrey", "blue"))
FeaturePlot(stroke_merged, features = c("P2ry12", "Tmem119", "Il1b", "Trem2", "Apoe", "Hif1a"), cols = c("lightgrey", "blue"))

# ---- 6.4 Stroke: Figure 3 prep - DotPlot of markers by cell type and condition ----
markers_fig3 <- c("P2ry12", "Tmem119", "Gfap", "Snap25", "Il1b", "Trem2", "Apoe", "Hif1a", "C1qa")
DotPlot(stroke_merged, features = markers_fig3, group.by = "predicted.subclass", split.by = "condition") + RotatedAxis()


# =============================================================================
# 7. TRACK 1: ALL-CELL ANALYSIS (Stroke)
# =============================================================================
# Pseudobulk aggregation, DESeq2 differential expression, system-wide enrichment
# Outputs: Figure 3 (heatmap), Figure 6 Part A (pathway bar plot)

# ---- 7.1 Pseudobulk: Aggregate cells per sample ----
# orig.ident = sham1, sham2, sham3, MCAO1, MCAO2, MCAO3 (6 samples)
if (length(Layers(stroke_merged[["RNA"]])) > 2) stroke_merged[["RNA"]] <- JoinLayers(stroke_merged[["RNA"]])
stroke_pseudobulk <- AggregateExpression(stroke_merged, assay = "RNA", slot = "counts",
                                         group.by = "orig.ident", return.seurat = FALSE)
pb_counts <- if (is.matrix(stroke_pseudobulk)) stroke_pseudobulk else stroke_pseudobulk[[1]]

# Design: samples with condition
coldata <- data.frame(
  sample = colnames(pb_counts),
  condition = ifelse(grepl("sham", colnames(pb_counts)), "Healthy", "Stroke"),
  row.names = colnames(pb_counts)
)
coldata$condition <- factor(coldata$condition, levels = c("Healthy", "Stroke"))

# ---- 7.2 DESeq2: System-wide differential expression ----
dds <- DESeqDataSetFromMatrix(countData = round(pb_counts),
                              colData = coldata,
                              design = ~ condition)
dds <- DESeq(dds)
stroke_pb_res <- results(dds, contrast = c("condition", "Stroke", "Healthy"))
stroke_pb_res <- stroke_pb_res[order(stroke_pb_res$padj, na.last = NA), ]

stroke_pb_up <- rownames(stroke_pb_res)[stroke_pb_res$log2FoldChange > 0 & stroke_pb_res$padj < 0.05]
stroke_pb_down <- rownames(stroke_pb_res)[stroke_pb_res$log2FoldChange < 0 & stroke_pb_res$padj < 0.05]

# ---- 7.3 Figure 3 (Track 1): Heatmap of environment genes across all cell types ----
env_genes <- c("Hif1a", "Apoe", "Gfap", "Il1b", "Trem2", "C1qa", "Vegfa", "Mmp9", "Cxcl10", "Nos2")
env_genes <- env_genes[env_genes %in% rownames(pb_counts)]
top_pb <- head(rownames(stroke_pb_res)[!is.na(stroke_pb_res$padj)], 20)
heatmap_genes <- unique(c(env_genes, top_pb))
heatmap_genes <- heatmap_genes[1:min(30, length(heatmap_genes))]
if (length(heatmap_genes) > 0) {
  pb_scaled <- t(scale(t(as.matrix(pb_counts[heatmap_genes, , drop = FALSE]))))
  pheatmap(pb_scaled,
           annotation_col = coldata["condition"],
           cluster_rows = TRUE, cluster_cols = TRUE,
           show_rownames = TRUE, show_colnames = TRUE,
           main = "Stroke Track 1: Environment genes (Pseudobulk, 6 samples)")
}

# ---- 7.3b Figure 3 (Track 1): Same heatmap, collapsed to Healthy vs Stroke only ----
# All shams combined into Healthy; all MCAO combined into Stroke (2 columns)
stroke_pseudobulk_cond <- AggregateExpression(stroke_merged, assay = "RNA", slot = "counts",
                                              group.by = "condition", return.seurat = FALSE)
pb_cond <- if (is.matrix(stroke_pseudobulk_cond)) stroke_pseudobulk_cond else stroke_pseudobulk_cond[[1]]
# Ensure Healthy, Stroke column order
cols_cond <- intersect(c("Healthy", "Stroke"), colnames(pb_cond))
pb_cond <- pb_cond[, cols_cond, drop = FALSE]

if (length(heatmap_genes) > 0 && all(heatmap_genes %in% rownames(pb_cond))) {
  pb_cond_scaled <- t(scale(t(as.matrix(pb_cond[heatmap_genes, , drop = FALSE]))))
  pheatmap(pb_cond_scaled,
           cluster_rows = TRUE, cluster_cols = FALSE,
           show_rownames = TRUE, show_colnames = TRUE,
           main = "Stroke Track 1: Environment genes (Healthy vs Stroke, collapsed)")
}

# ---- 7.4 System-wide enrichment + Figure 6 (Part A) ----
genes_pb_up <- rownames(stroke_pb_res)[stroke_pb_res$log2FoldChange > 0 & stroke_pb_res$padj < 0.05]
genes_pb_down <- rownames(stroke_pb_res)[stroke_pb_res$log2FoldChange < 0 & stroke_pb_res$padj < 0.05]
genes_pb_all <- unique(c(genes_pb_up, genes_pb_down))
entrez_pb <- if (length(genes_pb_all) > 0) {
  tryCatch(bitr(genes_pb_all, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID,
           error = function(e) NULL) } else NULL

ego_pb <- if (length(genes_pb_all) > 0) {
  enrichGO(gene = genes_pb_all, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
           ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2) } else NULL
kegg_pb <- if (length(entrez_pb) > 0 && !is.null(entrez_pb)) {
  enrichKEGG(gene = entrez_pb, organism = "mmu", pvalueCutoff = 0.05, qvalueCutoff = 0.2) } else NULL

# Figure 6 (Part A): Bar plot of high-level pathways
# Manual ggplot to avoid enrichplot barplot(...) compatibility warning with ggplot2
if (inherits(ego_pb, "enrichResult") && !is.null(ego_pb) && nrow(ego_pb@result) > 0) {
  df6a <- head(ego_pb@result, 15)
  df6a$Description <- factor(df6a$Description, levels = rev(df6a$Description))
  p6a <- ggplot(df6a, aes(x = Count, y = Description, fill = p.adjust)) +
    geom_bar(stat = "identity") + scale_fill_continuous(low = "red", high = "blue") +
    labs(title = "Figure 6A: Stroke system-wide GO enrichment (Track 1)", x = "Gene count", y = "") +
    theme_minimal() + theme(axis.text.y = element_text(size = 9))
  print(p6a)
}


# =============================================================================
# 8. AD: CELL TYPE ANNOTATION (SingleR + ImmGen)
# =============================================================================
# Immune-enriched dataset: ImmGen reference more appropriate than whole-brain Azimuth

# ---- 8.1 SingleR annotation ----
ref <- celldex::ImmGenData()  # Mouse immune reference (830 samples, 20 main types)
sce <- Seurat::as.SingleCellExperiment(ad_master)
pred <- SingleR(test = sce, ref = ref, labels = ref$label.main)
ad_master$cell_type_ImmGen <- pred$labels
table(ad_master$cell_type_ImmGen, ad_master$condition)

# ---- 8.2 AD visualizations (Figure 2, DimPlots, DotPlots) ----
p1 <- DimPlot(ad_master, group.by = "cell_type_ImmGen", label = TRUE, repel = TRUE) + NoLegend()
p2 <- DimPlot(ad_master, group.by = "condition")
p1 + p2
DimPlot(ad_master, group.by = "cell_type_ImmGen", split.by = "condition")

# Figure 2: Stacked bar of cell type proportions
counts_ad <- as.data.frame(table(ad_master$condition, ad_master$cell_type_ImmGen))
names(counts_ad) <- c("condition", "cell_type", "count")
props_ad <- counts_ad %>% group_by(condition) %>% mutate(prop = count / sum(count) * 100) %>% ungroup()
ggplot(props_ad, aes(x = condition, y = prop, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Condition", y = "Proportion (%)", fill = "Cell Type", title = "Figure 2: AD cell type proportions") +
  theme_minimal()

# DotPlot: DAM/homeostatic markers (exclude experimental genotypes for Healthy vs AD comparison)
ad_compare <- subset(ad_master, subset = condition != "Experimental conditions")
markers_ad <- c("P2ry12", "Tmem119", "Trem2", "Apoe", "Lpl", "Ctsb", "Il1b")
DotPlot(ad_compare, features = markers_ad, group.by = "cell_type_ImmGen", split.by = "condition",
        cols = c("lightgrey", "white", "blue")) + RotatedAxis()
DotPlot(ad_master, features = c(markers_ad, "C1qa", "Gfap"), group.by = "cell_type_ImmGen",
        cols = c("lightgrey", "blue")) + RotatedAxis()




# =============================================================================
# 9. TRACK 2: MICROGLIA-ONLY ANALYSIS
# =============================================================================
# Subset to microglia, re-cluster, differential expression (Healthy vs Disease)
# Stroke: Micro-PVM | AD: cell_type_ImmGen == "Microglia"

# ---- 9.1 Stroke: Microglia subset and re-analysis ----
stroke_micro <- subset(stroke_merged, subset = predicted.subclass == "Micro-PVM")
saveRDS(stroke_micro, file = "C:\\Users\\chorc\\Project\\stroke_data_microglia_subset.RDS")

if (length(Layers(stroke_micro[["RNA"]])) > 2) stroke_micro[["RNA"]] <- JoinLayers(stroke_micro[["RNA"]])
stroke_micro <- RunPCA(stroke_micro)
stroke_micro <- FindNeighbors(stroke_micro, dims = 1:15)
stroke_micro <- FindClusters(stroke_micro, resolution = 0.3)
stroke_micro <- RunUMAP(stroke_micro, dims = 1:15)

DimPlot(stroke_micro, group.by = "seurat_clusters", label = TRUE, repel = TRUE)
DimPlot(stroke_micro, group.by = "seurat_clusters", split.by = "condition")
VlnPlot(stroke_micro, features = c("P2ry12", "Tmem119", "Il1b", "Trem2", "Apoe", "C1qa"), group.by = "condition")


# ---- 9.2 Stroke: Differential expression (Healthy vs Stroke) ----
Idents(stroke_micro) <- "condition"
stroke_micro_deg <- FindMarkers(stroke_micro, ident.1 = "Stroke", ident.2 = "Healthy",
                                test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.25)
stroke_micro_up <- rownames(stroke_micro_deg)[stroke_micro_deg$avg_log2FC > 0 & stroke_micro_deg$p_val_adj < 0.05]
stroke_micro_down <- rownames(stroke_micro_deg)[stroke_micro_deg$avg_log2FC < 0 & stroke_micro_deg$p_val_adj < 0.05]

# VlnPlot: top 6 most changed genes (by absolute log2FC) between Healthy vs Stroke
deg_by_fc <- stroke_micro_deg[order(abs(stroke_micro_deg$avg_log2FC), decreasing = TRUE), ]
top6_changed <- head(rownames(deg_by_fc), 6)
VlnPlot(stroke_micro, features = top6_changed, group.by = "condition", ncol = 3)

# ---- 9.3 Stroke: Microglia heatmaps (Figure 3 detailed) ----
# Top 25 upregulated and top 25 downregulated for clear visualization
n_top <- 25
deg_sorted <- stroke_micro_deg[order(stroke_micro_deg$avg_log2FC, decreasing = TRUE), ]
heatmap_genes <- c(
  rownames(deg_sorted)[1:n_top],                    # upregulated in Stroke
  rownames(deg_sorted)[(nrow(deg_sorted) - n_top + 1):nrow(deg_sorted)]  # downregulated in Stroke
)

# Downsample cells for readable heatmap (omit downsample to use all cells)
set.seed(42)
cells_use <- c(
  sample(colnames(stroke_micro)[stroke_micro$condition == "Healthy"], min(200, sum(stroke_micro$condition == "Healthy"))),
  sample(colnames(stroke_micro)[stroke_micro$condition == "Stroke"], min(200, sum(stroke_micro$condition == "Stroke")))
)

stroke_micro_sub <- subset(stroke_micro, cells = cells_use)
stroke_micro_sub <- ScaleData(stroke_micro_sub, features = heatmap_genes)

DoHeatmap(stroke_micro_sub, features = heatmap_genes, group.by = "condition", size = 3) +
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(axis.text.y = element_text(size = 8))

# ---- 9.4 Stroke: Heatmap of top 100 DEGs ----
# Top 100 by adjusted p-value (most significant)
deg_by_pval <- stroke_micro_deg[order(stroke_micro_deg$p_val_adj), ]
top100_genes <- rownames(deg_by_pval)[1:min(100, nrow(deg_by_pval))]

stroke_micro_sub100 <- subset(stroke_micro, cells = cells_use)
stroke_micro_sub100 <- ScaleData(stroke_micro_sub100, features = top100_genes)

DoHeatmap(stroke_micro_sub100, features = top100_genes, group.by = "condition", size = 3) +
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(axis.text.y = element_text(size = 6))

# ---- 9.5 AD: Microglia subset and re-clustering ----
ad_micro <- subset(ad_master, cell_type_ImmGen == "Microglia")
if (length(Layers(ad_micro[["RNA"]])) > 2) ad_micro[["RNA"]] <- JoinLayers(ad_micro[["RNA"]])
ad_micro <- RunPCA(ad_micro)
ad_micro <- FindNeighbors(ad_micro, dims = 1:15)
ad_micro <- FindClusters(ad_micro, resolution = 0.3)
ad_micro <- RunUMAP(ad_micro, dims = 1:15)
DimPlot(ad_micro, group.by = c("cell_type_ImmGen", "condition", "seurat_clusters"))

# =============================================================================
# 10. DOWNSTREAM ANALYSES (Stroke Microglia)
# =============================================================================
# Marker detection, GO/KEGG/Reactome enrichment, TF annotation, PPI network
# Outputs: Figures 4 (PPI), 5 (upregulated pathways), 6B (microglia enrichment)

# ---- 10.1 Marker gene detection (DE between clusters) ----
# Microglia clusters from re-analysis (SAM vs homeostatic sub-states)
Idents(stroke_micro) <- "seurat_clusters"
stroke_cluster_markers <- FindAllMarkers(stroke_micro, test.use = "wilcox",
                                         min.pct = 0.1, logfc.threshold = 0.25,
                                         only.pos = TRUE)

stroke_cluster_markers %>% group_by(cluster) %>% slice_min(n = 5, order_by = p_val_adj)

# ---- 10.2 GO/KEGG/Reactome enrichment ----
# Use upregulated genes in Stroke (SAM-like)
genes_up <- stroke_micro_up
genes_down <- stroke_micro_down

# Convert symbols to Entrez for KEGG
entrez_up <- bitr(genes_up, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID
entrez_down <- bitr(genes_down, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID

# GO enrichment (Biological Process)
ego_up <- enrichGO(gene = genes_up, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                  ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
ego_down <- enrichGO(gene = genes_down, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                    ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)

head(ego_up, 10)
head(ego_down, 10)

# KEGG enrichment
kegg_up <- enrichKEGG(gene = entrez_up, organism = "mmu", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
kegg_down <- enrichKEGG(gene = entrez_down, organism = "mmu", pvalueCutoff = 0.05, qvalueCutoff = 0.2)

# Reactome enrichment
reactome_up <- enrichPathway(gene = entrez_up, organism = "mouse", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
reactome_down <- enrichPathway(gene = entrez_down, organism = "mouse", pvalueCutoff = 0.05, qvalueCutoff = 0.2)

# Enrichr alternative: setEnrichrSite("Enrichr"); enrichr(genes_up, c("GO_Biological_Process_2023", ...))

# ---- 10.3 Functional annotation of transcription factors ----
# Get mouse genes annotated to DNA-binding transcription factor activity (GO:0003700)
tf_df <- select(org.Mm.eg.db, keys = "GO:0003700", keytype = "GO", columns = "ENTREZID")
tf_entrez <- unique(na.omit(tf_df$ENTREZID))
tf_symbols <- bitr(tf_entrez, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Mm.eg.db)$SYMBOL

# Which stroke DEGs are transcription factors?
stroke_tf_up <- intersect(genes_up, tf_symbols)
stroke_tf_down <- intersect(genes_down, tf_symbols)

cat("TFs upregulated in Stroke:", paste(stroke_tf_up, collapse = ", "), "\n")
cat("TFs downregulated in Stroke:", paste(stroke_tf_down, collapse = ", "), "\n")

# ---- 10.4 Protein-protein interaction network (Figure 4) ----
# Use top DEGs for network (STRINGdb limits query size)
genes_ppi <- unique(c(head(stroke_micro_up, 100), head(stroke_micro_down, 100)))

string_db <- STRINGdb$new(version = "11.5", species = 10090, score_threshold = 400)
genes_mapped <- string_db$map(data.frame(gene = genes_ppi), "gene", removeUnmappedRows = TRUE)

if (nrow(genes_mapped) > 0) {
  g <- string_db$get_subnetwork(genes_mapped$STRING_id)
  if (igraph::vcount(g) > 0) {
    plot(g, vertex.size = 5, vertex.label.cex = 0.6,
         layout = igraph::layout_with_fr(g),
         main = "Stroke microglia DEGs - PPI network")
  }
}

# ---- 10.5 DGE + enrichment summary and Figures 5, 6B ----
# DGE already done above (stroke_micro_deg). Summary enrichment on combined DEG list
genes_all <- unique(c(genes_up, genes_down))
entrez_all <- bitr(genes_all, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID

ego_combined <- enrichGO(gene = genes_all, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                         ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)

# Dotplot of top enriched terms
if (inherits(ego_combined, "enrichResult") && nrow(ego_combined@result) > 0) {
  dotplot(ego_combined, showCategory = 15)
}

# ---- Figure 5: Bar plot (Acute Cytokine Production / Stroke microglia enrichment) ----
# Manual ggplot to avoid enrichplot barplot(...) compatibility warning with ggplot2
if (inherits(ego_up, "enrichResult") && nrow(ego_up@result) > 0) {
  df5 <- head(ego_up@result, 15)
  df5$Description <- factor(df5$Description, levels = rev(df5$Description))
  p5 <- ggplot(df5, aes(x = Count, y = Description, fill = p.adjust)) +
    geom_bar(stat = "identity") + scale_fill_continuous(low = "red", high = "blue") +
    labs(title = "Figure 5: Stroke microglia - upregulated in Stroke (SAM-like)", x = "Gene count", y = "") +
    theme_minimal() + theme(axis.text.y = element_text(size = 9))
  print(p5)
}

# ---- Figure 6 (Part B): Bar plot of microglia-specific pathway enrichment ----
if (inherits(ego_combined, "enrichResult") && nrow(ego_combined@result) > 0) {
  df6b <- head(ego_combined@result, 15)
  df6b$Description <- factor(df6b$Description, levels = rev(df6b$Description))
  p6b <- ggplot(df6b, aes(x = Count, y = Description, fill = p.adjust)) +
    geom_bar(stat = "identity") + scale_fill_continuous(low = "red", high = "blue") +
    labs(title = "Figure 6B: Stroke microglia pathway enrichment", x = "Gene count", y = "") +
    theme_minimal() + theme(axis.text.y = element_text(size = 9))
  print(p6b)
}


# =============================================================================
# EXPLORATORY FIGURES: Let the data show what is happening
# =============================================================================
# Four figures to draw conclusions from the data (no imposed genes/pathways)
# Run after sections 6 (stroke annotation) and 9 (stroke microglia) are complete

# ---- Figure E1: UMAP (all cells) - Condition overlay and split ----
# Does the transcriptome globally separate Healthy vs Stroke?
p_e1a <- DimPlot(stroke_merged, group.by = "condition") +
  ggtitle("E1a: All cells - Healthy vs Stroke")
p_e1b <- DimPlot(stroke_merged, group.by = "predicted.subclass", label = TRUE, repel = TRUE) +
  ggtitle("E1b: All cells - Cell type")
p_e1a + p_e1b
DimPlot(stroke_merged, group.by = "predicted.subclass", split.by = "condition") +
  ggtitle("E1c: All cells - Cell type, split by condition")

# ---- Figure E2: Cell type proportions by condition (stacked bar) ----
# Which cell types increase/decrease in stroke?
props_e2 <- as.data.frame(prop.table(table(stroke_merged$predicted.subclass, stroke_merged$condition), margin = 2) * 100)
names(props_e2) <- c("cell_type", "condition", "pct")
ggplot(props_e2, aes(x = condition, y = pct, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Condition", y = "Proportion (%)", fill = "Cell type",
       title = "E2: Cell type proportions - Does composition shift in stroke?") +
  theme_minimal()

# ---- Figure E3: Microglia UMAP - Condition and cluster ----
# Do Healthy vs Stroke microglia occupy different transcriptional states?
p_e3a <- DimPlot(stroke_micro, group.by = "condition") +
  ggtitle("E3a: Microglia - Healthy vs Stroke")
p_e3b <- DimPlot(stroke_micro, group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
  ggtitle("E3b: Microglia - Re-cluster sub-states")
p_e3a + p_e3b
DimPlot(stroke_micro, group.by = "seurat_clusters", split.by = "condition") +
  ggtitle("E3c: Microglia - Clusters split by condition")

# ---- E3 DEEP DIVE: What do the clusters mean? What changes between Healthy and Stroke? ----
# 1. Cluster composition by condition: which clusters are Healthy- vs Stroke-enriched?
tbl_e3 <- table(stroke_micro$seurat_clusters, stroke_micro$condition)
tbl_e3
prop_e3 <- prop.table(tbl_e3, margin = 2) * 100  # % of each condition in each cluster
prop_e3
# Within each cluster: % Healthy vs Stroke
props_df_e3 <- as.data.frame(prop.table(tbl_e3, margin = 1) * 100)
names(props_df_e3) <- c("cluster", "condition", "pct")
ggplot(props_df_e3, aes(x = cluster, y = pct, fill = condition)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "Cluster", y = "Proportion (%)", fill = "Condition",
       title = "E3d: Within each cluster - % Healthy vs Stroke") +
  theme_minimal()

# 2. Top markers per cluster: what genes DEFINE each cluster?
Idents(stroke_micro) <- "seurat_clusters"
cluster_markers <- stroke_cluster_markers %>% group_by(cluster) %>% slice_min(n = 5, order_by = p_val_adj)
print(cluster_markers[, c("cluster", "gene", "avg_log2FC", "p_val_adj")])





# 3. DotPlot of top 3 markers per cluster - visualize which genes define which state
top3_per_cluster <- stroke_cluster_markers %>% group_by(cluster) %>% slice_min(n = 3, order_by = p_val_adj)
genes_e3 <- unique(top3_per_cluster$gene)
DotPlot(stroke_micro, features = genes_e3, group.by = "seurat_clusters", split.by = "condition",
        cols = c("lightgrey", "white", "blue")) + RotatedAxis() +
  ggtitle("E3e: Cluster-defining genes, split by condition")


# 4. Compare most Stroke-enriched cluster to most Healthy-enriched cluster
#    What genes distinguish the "stroke microglia state" from the "healthy state"?
cluster_cond_pct <- as.data.frame(prop.table(tbl_e3, margin = 1))
names(cluster_cond_pct) <- c("cluster", "condition", "pct")
stroke_pct <- cluster_cond_pct %>% filter(condition == "Stroke") %>% arrange(desc(pct))
healthy_pct <- cluster_cond_pct %>% filter(condition == "Healthy") %>% arrange(desc(pct))
most_stroke_cluster <- as.character(stroke_pct$cluster[1])
most_healthy_cluster <- as.character(healthy_pct$cluster[1])
cat("Most Stroke-enriched cluster:", most_stroke_cluster, "\n")
cat("Most Healthy-enriched cluster:", most_healthy_cluster, "\n")
markers_stroke_vs_healthy_cluster <- FindMarkers(stroke_micro, ident.1 = most_stroke_cluster,
                                                 ident.2 = most_healthy_cluster,
                                                 test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.25)
cat("\nTop 15 genes defining Stroke cluster", most_stroke_cluster, "vs Healthy cluster", most_healthy_cluster, ":\n")
print(head(markers_stroke_vs_healthy_cluster[order(markers_stroke_vs_healthy_cluster$avg_log2FC, decreasing = TRUE), ], 15))

# ---- Figure E4: Microglia volcano plot - Full gene change landscape ----
# Every gene: which actually change between Healthy and Stroke? (data-driven)
df_volcano <- as.data.frame(stroke_micro_deg)
df_volcano$gene <- rownames(df_volcano)
df_volcano$neglog10p <- -log10(pmax(df_volcano$p_val_adj, 1e-300))
df_volcano$significant <- df_volcano$p_val_adj < 0.05
ggplot(df_volcano, aes(x = avg_log2FC, y = neglog10p, color = significant)) +
  geom_point(alpha = 0.5, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "darkblue")) +
  labs(x = "log2 Fold Change (Stroke vs Healthy)", y = "-log10(adjusted p-value)",
       title = "E4: Microglia - Volcano plot (all genes)") +
  theme_minimal() + theme(legend.position = "none")

