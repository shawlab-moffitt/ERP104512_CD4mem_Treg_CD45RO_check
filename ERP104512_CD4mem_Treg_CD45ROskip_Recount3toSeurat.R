



library(data.table)
library(dplyr)
library(recount)
library(recount3)
library(IRanges)
library(GenomicRanges)
library(rtracklayer)
library(GenomicFeatures)


proj_name <- "CD4mem_Treg"
proj <- "ERP104512"
#jxncoord <- "chr22:28796127-28796153"
jxncoord <- "chr1:198692372-198703297" # there is a repeat
gene <- "PTPRC"
buffer <- 3
verbose <- TRUE
#gtf_ref_file <- "M:\\dept\\Dept_BBSR\\Projects\\Shaw_Timothy\\3352_Splicing_Pipeline_2021\\references\\hg38_release35_GRCh38.p13\\GTF\\gencode.v35.primary_assembly.annotation.gtf"
gtf_ref_file <- "/Users/4472414/Documents/Current_Manuscripts/JunctionScope/gencode.v35.primary_assembly.annotation.gtf"
#"/Volumes/Shaw_Timothy/3352_Splicing_Pipeline_2021/references/hg38_release35_GRCh38.p13/GTF/gencode.v35.primary_assembly.annotation.gtf"
out_dir <- "/Users/4472414/Documents/Current_Manuscripts/JunctionScope/Recount_CD45RO_Test_CD4Tcells_ERP104512_20260513/"


# Setup output dir
if (!dir.exists(out_dir)) {
  dir.create(out_dir,showWarnings = FALSE,recursive = TRUE)
}


library(recount3)
library(SummarizedExperiment)
library(Seurat)
library(Matrix)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(ggplot2)
# Find project
projects <- available_projects()

proj <- subset(projects, project == "ERP104512")  # replace accession

# Download gene-level data
rse <- create_rse(
  project_info = proj,
  type = "gene",
  annotation = "gencode_v26"
)

# recount3 counts are coverage-style; convert to read counts
rse <- compute_read_counts(rse)

sum(rse)
# Extract count matrix
if (inherits(rse, "SummarizedExperiment")) {
  counts <- assays(rse)$counts
} else {
  counts <- rse
}


# Get Ensembl IDs from counts matrix
ensembl_ids <- rownames(counts)

# Remove Ensembl version numbers
ensembl_ids_clean <- sub("\\..*", "", ensembl_ids)

# Convert Ensembl -> Gene Symbol
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids_clean,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Keep Ensembl ID if symbol missing
gene_symbols[is.na(gene_symbols)] <- ensembl_ids_clean[is.na(gene_symbols)]

# Make symbols unique
gene_symbols <- make.unique(gene_symbols)

# Replace rownames
rownames(counts) <- gene_symbols


# Metadata
meta <- as.data.frame(colData(rse))
rownames(meta) <- colnames(counts)

# Create Seurat object
seu <- CreateSeuratObject(
  counts = counts,
  project = "recount3_scRNA"
)

meta <- data.frame(
  cell_id = colnames(counts)
)

rownames(meta) <- meta$cell_id

seu <- CreateSeuratObject(
  counts = counts,
  meta.data = meta
)
seu

# Basic QC
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Optional filtering
seu <- subset(
  seu,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    percent.mt < 20
)

# Normalize
seu <- NormalizeData(
  seu,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# Variable genes
seu <- FindVariableFeatures(
  seu,
  selection.method = "vst",
  nfeatures = 2000
)

# Scale data
seu <- ScaleData(seu)

# PCA
seu <- RunPCA(
  seu,
  features = VariableFeatures(seu)
)

# Visualize PCA
#ElbowPlot(seu, ndims = 50)

# Clustering
seu <- FindNeighbors(seu, dims = 1:30)

seu <- FindClusters(
  seu,
  resolution = 0.5
)

# UMAP
seu <- RunUMAP(seu, dims = 1:30)

# Plot UMAP
DimPlot(
  seu,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
)



# Define gene groups
gene_groups <- list(
  "Immune" = c("PTPRC"),
  "Bcell" = c("CD19", "MS4A1"),
  "Plasma cells" = c("MZB1", "TNFRSF17"),
  "pDC" = c("IL3RA", "IRF7", "TCF4"),
  "DC" = c("CD141", "CLEC9A", "XCR1", "IRF8", "CADM1", "TLR3", "CCR7"),
  "AgPresent" = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1"),
  "myeloid" = c("LYZ", "CCR2", "CD14", "FCGR3A", "ITGAM", "ITGAX", "CD68", "CD163", "MRC1"),
  "myeloidstate" = c("SPP1", "CXCR9", "TREM2", "VSIR"),
  "Treg" = c("IL2RA", "FOXP3", "CTLA4", "TNFRSF18"),
  "CD4_CD8_Tcells" = c("CD3D", "CD3E", "CD4", "CD8A", "GZMB", "PRF1", "PDCD1"),
  "NK" = c("NCAM1", "NCR1", "KLRK1", "KLRD1", "KLRC1"),
  "CellCycle" = c("MKI67", "CDKN2A"),
  "Neutrophils" = c("CEACAM8", "FUT4", "MPO"),
  "Endothelium" = c("EPAS1", "EMP1", "VWF", "PECAM1", "IFI27"),
  "Fibroblast" = c("DCN", "LUM", "FBLN1", "SFRP2", "COL1A1"),
  "Muscle" = c("TAGLN", "ACTA2", "ACTG2", "MYH11", "MYL9"),
  "Mast" = c("TPSAB1", "KIT", "CPA3", "FCER1A")
  #"gdT" = c("TRDC", "TRGC1", "TRGC2", "TRDV1", "TRDV2", "TRDV3")
)
# Generate DotPlot
dotplot <- DotPlot(seu, features = gene_groups, group.by = "seurat_clusters") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "DotPlot with Grouped Genes")
dotplot
# Use external_id as rownames
rownames(proj_jxn_data4) <- proj_jxn_data4$external_id

# Optional: remove the column afterward
proj_jxn_data4$external_id <- NULL

# Keep only cells present in Seurat
proj_jxn_data4 <- proj_jxn_data4[
  colnames(seu),
  ,
  drop = FALSE
]

# Add to Seurat metadata
seu <- AddMetaData(
  object = seu,
  metadata = proj_jxn_data4
)
head(seu@meta.data)
VlnPlot(
  seu,
  features = "PTPRC_Jxn_CountsPerMillion",
  group.by = "seurat_clusters",
  pt.size = 0.1
)
