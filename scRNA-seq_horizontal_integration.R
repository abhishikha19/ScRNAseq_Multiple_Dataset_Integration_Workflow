# ============================================================
# Single-cell RNA-seq Integration Workflow using Seurat
# ============================================================


# ============================================================
# Project Goal: is to identify different cell population & their key genetic mechanism in heopatoblastoma cells(NCBI GEO GSE180665) through ScRNA-seq analysis
#understand gene expression pattern in tumor and identify intratumor cell types
#============================================================
  # - Integrate multiple scRNA-seq datasets
  # - Correct batch effects across patients/samples
  # - Identify cell populations and heterogeneity
  # ============================================================

# -----------------------------
# 1. Project Overview
# -----------------------------
# Dataset: Hepatoblastoma scRNA-seq (NCBI GEO: GSE180665)
#
# Objectives:
# - Identify cell populations in tumor samples
# - Study gene expression patterns
# - Understand intratumor heterogeneity
# - Integrate multiple patient datasets
# - Correct batch effects (horizontal integration)

#data download:
#type accession id at NCBI GEO (NCBI GEO GSE180665)
#select GSE180665_RAW.tar and click custom data
#download all the filtered feature barcode matrix for each pateint and each tissue type

#uncompress downloded tar.gz files
#for loop to uncompress tar.gz files

# Set working directory (update path)
setwd("~/Desktop/single_cell_rna_seq/Integrate_Single_cell_Rna_seq_data")

# -----------------------------
# 2. Load required libraries
# -----------------------------
library(Seurat)
library(ggplot2)
library(tidyverse)
library(gridExtra)

# -----------------------------
# 3. Read all dataset folders
# -----------------------------
# List all directories inside 'data/' (each folder = one sample)
dir_folder <- list.dirs(path = 'data/', recursive = FALSE, full.names = FALSE)
# View folders
dir_folder   # Expect ~7 folders

# -----------------------------
# 4. Read data and create Seurat objects
# -----------------------------
# Each folder contains:
# - matrix.mtx.gz
# - features.tsv.gz
# - barcodes.tsv.gz

# Create Seurat objects for each dataset
for (x in dir_folder) {
  sample_name <- gsub('_filtered_feature_bc_matrix', '', x)

  count_matrix <- ReadMtx(
    mtx = paste0('data/', x, '/matrix.mtx.gz'),
    features = paste0('data/', x, '/features.tsv.gz'),
    cells = paste0('data/', x, '/barcodes.tsv.gz')
  )

  assign(sample_name, CreateSeuratObject(counts = count_matrix))
}

# Now multiple Seurat objects are created (one per sample)

# -----------------------------
# 5. Merge all datasets
# -----------------------------
# Combine all Seurat objects into one

merged_seurat <- merge(
  HB17_background,
  y = c(HB17_PDX, HB17_tumor, HB30_PDX, HB30_tumor, HB53_background, HB53_tumor),
  add.cell.ids = ls()[6:12],
  project = 'HB_dataset'
)

# Check merged object
merged_seurat   # ~77K cells
# View metadata
View(merged_seurat@meta.data)
# -----------------------------
# 6. Metadata processing
# -----------------------------

# Add sample column in metadata
merged_seurat$sample <- rownames(merged_seurat@meta.data)

# Split sample into Patient, Type, Barcode
merged_seurat$sample <- rownames(merged_seurat@meta.data)
merged_seurat@meta.data <- separate(
  merged_seurat@meta.data,
  col = 'sample',
  into = c('Patient', 'Type', 'Barcode'),
  sep = '_'
)
# View metadata
View(merged_seurat@meta.data)

# -----------------------------
# 7. Quality Control (QC)
# -----------------------------
# Calculate mitochondrial gene percentage
merged_seurat$mitoPercent <- PercentageFeatureSet(merged_seurat, pattern = '^MT-')

# Filtering  cells based on QC thresholds
merged_seurat_filtered_data <- subset(
  merged_seurat,
  subset = nCount_RNA > 800 & nFeature_RNA > 500 & mitoPercent < 10
)

# Check filtered data
merged_seurat_filtered_data


# -----------------------------
# 8. Standard preprocessing
# -----------------------------
# Normalize data
merged_seurat_filtered_data <- NormalizeData(merged_seurat_filtered_data)
# Find highly variable genes
merged_seurat_filtered_data <- FindVariableFeatures(merged_seurat_filtered_data)
# Scale data
merged_seurat_filtered_data <- ScaleData(merged_seurat_filtered_data)
# Run PCA
merged_seurat_filtered_data <- RunPCA(merged_seurat_filtered_data)
# Determine number of PCs
ElbowPlot(merged_seurat_filtered_data)
# Build neighbor graph
merged_seurat_filtered_data <- FindNeighbors(merged_seurat_filtered_data, dims = 1:20)
# Cluster cells
merged_seurat_filtered_data <- FindClusters(merged_seurat_filtered_data)
# Run UMAP
merged_seurat_filtered_data <- RunUMAP(merged_seurat_filtered_data, dims = 1:20)

# -----------------------------
# 9. Visualization before integration
# -----------------------------
p1 <- DimPlot(merged_seurat_filtered_data, reduction = 'umap', group.by = 'Patient')
p2 <- DimPlot(merged_seurat_filtered_data, reduction = 'umap', group.by = 'Type')

# Plot side by side
grid.arrange(p1, p2, ncol = 2)
# -----------------------------
# 10. Integration workflow (Batch correction)
# -----------------------------
# Split dataset by patient

obj.list <- SplitObject(merged_seurat_filtered_data, split.by = 'Patient')

# Normalize each dataset separately
for (i in 1:length(obj.list)) {
  obj.list[[i]] <- NormalizeData(obj.list[[i]])
  obj.list[[i]] <- FindVariableFeatures(obj.list[[i]])
}
# Select features for integration
features <- SelectIntegrationFeatures(object.list = obj.list)
# Find integration anchors (CCA method)
anchors <- FindIntegrationAnchors(object.list = obj.list, anchor.features = features)
# Integrate datasets
seurat.integrated <- IntegrateData(anchorset = anchors)

# -----------------------------
# 11. Post-integration analysis
# -----------------------------
# Scale integrated data
seurat.integrated <- ScaleData(seurat.integrated)
# Run PCA
seurat.integrated <- RunPCA(seurat.integrated)
# Run UMAP
seurat.integrated <- RunUMAP(seurat.integrated, dims = 1:50)
# -----------------------------
# 12. Visualization after integration
# -----------------------------
p3 <- DimPlot(seurat.integrated, reduction = 'umap', group.by = 'Patient')
p4 <- DimPlot(seurat.integrated, reduction = 'umap', group.by = 'Type')

# Compare before vs after integration
grid.arrange(p1, p2, p3, p4, ncol = 2)
