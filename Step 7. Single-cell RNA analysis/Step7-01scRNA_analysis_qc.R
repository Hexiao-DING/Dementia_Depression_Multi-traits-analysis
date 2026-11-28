#@author: Li Na, SCU, SKLB
# ============================================================
# ========================= DEM data =========================
# ============================================================
seu.obj <- readRDS("01_rawdata/GSE303823_rna_annotated.rds")
seu.obj@meta.data %>% head()
DefaultAssay(seu.obj)
table(seu.obj@meta.data[["group"]])
table(seu.obj@meta.data[["sex"]])
seu.obj$diagnosis <- dplyr::case_when(
  seu.obj$group == "CTRL" ~ "Control",
  seu.obj$group %in% c("ADD", "DLB", "PDD") ~ "DEM",
  TRUE ~ NA_character_
)
table(seu.obj$group, useNA = "ifany")
table(seu.obj$diagnosis, useNA = "ifany")
seu.obj[["percent.rp"]] <- PercentageFeatureSet(seu.obj, pattern = "^RP[SL]")
seu.obj[["percent.hb"]] <- PercentageFeatureSet(seu.obj, pattern = "^HB[^(P)]")
VlnPlot(seu.obj, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.5, group.by = "orig.ident")
table(seu.obj$diagnosis,seu.obj$cell.type)
seu.obj = subset(seu.obj,
                 nFeature_RNA < 9000 &
                 nCount_RNA < 60000
                 )
table(seu.obj$diagnosis,seu.obj$cell.type)
seu.obj$celltype_short <- factor(
  seu.obj$cell.type,
  levels = c(
    "Oligodendrocyte",
    "Astrocyte",
    "OPC",
    "Microglia",
    "Excitatory neuron",
    "Inhibitory neuron",
    "Endothelial cell",
    "Ependymal cell"
  ),
  labels = c(
    "Oligo",
    "Astro",
    "OPC",
    "Micro",
    "ExN",
    "InN",
    "Endo",
    "Epend"
  )
)
DefaultAssay(seu.obj) <- "RNA"
Layers(seu.obj[["RNA"]])
#seurat_obj <- PrepSCTFindMarkers(seurat_obj, assay = "SCT")
seu.obj <- NormalizeData(
  seu.obj,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000
)
Idents(seu.obj) <- "cell.type"
seu.ad <- subset(seu.obj, subset = group %in% c("CTRL", "ADD"))
table(seu.ad$diagnosis,seu.ad$cell.type)
table(seu.ad$diagnosis)
table(seu.ad$cell.type)
save(seu.obj,file='./03_snRNA_qc/DEM/seurat_dem.Rdata')
save(seu.ad,file='./03_snRNA_qc/DEM/seurat_ad.Rdata')

# ============================================================
# ========================= MDD data =========================
# ============================================================
# -------------------- 1. Reading data：matrix_data --------------------
folder_path <- "./01_rawdata"
#readLines(gzfile(file.path(folder_path, "GSE213982_combined_counts_matrix_genes_rows.csv.gz")), n = 1)
matrix_data <- ReadMtx(
  mtx = file.path(folder_path, "GSE213982_combined_counts_matrix.mtx.gz"),
  cells = file.path(folder_path, "GSE213982_combined_counts_matrix_cells_columns.csv.gz"),
  features = file.path(folder_path, "GSE213982_combined_counts_matrix_genes_rows.csv.gz"),
  feature.column = 1,
  cell.sep = ",",
  skip.cell = 1,
  feature.sep = ",",
  skip.feature = 1
)
barcodes <- read.csv(file.path(folder_path, "GSE213982_combined_counts_matrix_cells_columns.csv.gz"), stringsAsFactors=FALSE)$x
split_list <- strsplit(barcodes, "\\.")
sample_id <- sapply(split_list, function(x) x[1])
table(sample_id)
keep <- sample_id != "M24_2"
matrix_data <- matrix_data[, keep]
barcodes <- barcodes[keep]
save(barcodes,matrix_data,file="./03_snRNA_qc/MDD/MDD_matrix_data.Rdata")
# -------------------- 2. Parse the barcode information：cell_type--------------------
major_cell_type <- sapply(split_list, function(x) x[3])
sub_cell_type <- sapply(split_list, function(x) x[4])
table(major_cell_type)
table(sub_cell_type)
cell_type_info <- sapply(split_list, function(x) paste(tail(x, 2), collapse = "."))
table(cell_type_info)
sample_id <- sample_id[keep]
cell_type_info <- cell_type_info[keep]
save(sample_id,cell_type_info,file="./03_snRNA_qc/MDD/MDD_cell_type.Rdata")
# -------------------- 3. Load sample information file --------------------
gse1 <- getGEO("GSE144136", GSEMatrix = TRUE)
gse2 <- getGEO("GSE213982", GSEMatrix = TRUE)
# Male cohort
sample_info0 <- pData(phenoData(gse1[[1]]))
sample_info0$title <- sub("^(\\d+).*", "M\\1", sample_info0$title)
sample_info0$chemistry <- "Male"
sample_info0$batch <- "Male"
# Female cohort
sample_info1 <- pData(phenoData(gse2[[1]]))
sample_info2 <- pData(phenoData(gse2[[2]]))
sample_info1$chemistry <- sub(".*Chemistry:\\s*", "", sample_info1$description)
sample_info1$batch <- sub("Batch:\\s*([^,]+).*", "\\1", sample_info1$description)
sample_info2$chemistry <- sub(".*Chemistry:\\s*", "", sample_info2$description)
sample_info2$batch <- sub("Batch:\\s*([^,]+).*", "\\1", sample_info2$description)
# Merge sample information
sample_info <- rbind(
  sample_info0[,c("title","geo_accession","platform_id","group:ch1","Sex:ch1","chemistry","batch")],
  sample_info1[,c("title","geo_accession","platform_id","group:ch1","Sex:ch1","chemistry","batch")],
  sample_info2[,c("title","geo_accession","platform_id","group:ch1","Sex:ch1","chemistry","batch")]
)
# Generate sample sheet
sample_sheet <- data.frame(
  sample_id = sample_info$title,
  diagnosis = ifelse(sample_info$`group:ch1`=="Control", "Control", "MDD"),
  sex = sample_info$`Sex:ch1`,
  platform = sample_info$platform_id,
  chemistry = sample_info$chemistry,
  batch = sample_info$batch
)
# M25 was excluded in the original study due to low-quality sequencing runs
sample_sheet <- sample_sheet[sample_sheet$sample_id!="M25",]
# Check
sample_sheet$qc_group <- ifelse(
  sample_sheet$sex=="Male", "Male",
  ifelse(sample_sheet$chemistry=="v2", "Female_v2", "Female_v3")
)
table(sample_sheet$qc_group)
table(sample_sheet$batch)
table(sample_sheet$sex, sample_sheet$diagnosis)
table(sample_sheet$chemistry, sample_sheet$diagnosis)
save(sample_sheet,file="./03_snRNA_qc/MDD/MDD_sample_sheet.Rdata")
# -------------------- 4. Create a Seurat object --------------------
load(file="./03_snRNA_qc/MDD/MDD_matrix_data.Rdata")
load(file="./03_snRNA_qc/MDD/MDD_cell_type.Rdata")
load(file="./03_snRNA_qc/MDD/MDD_sample_sheet.Rdata")
meta_df <- data.frame(
  row.names = barcodes, 
  sample = sample_id,
  cell_type = cell_type_info,
  diagnosis = sample_sheet$diagnosis[match(sample_id, sample_sheet$sample_id)],
  sex = sample_sheet$sex[match(sample_id, sample_sheet$sample_id)],
  platform = sample_sheet$platform[match(sample_id, sample_sheet$sample_id)],
  batch = sample_sheet$batch[match(sample_id, sample_sheet$sample_id)],
  chemistry = sample_sheet$chemistry[match(sample_id, sample_sheet$sample_id)],
  qc_group = sample_sheet$qc_group[match(sample_id, sample_sheet$sample_id)],
  stringsAsFactors = FALSE
)
seurat_obj <- CreateSeuratObject(
  counts = matrix_data,
  project = "SeuratObject",
  min.cells = 3,    
  min.features = 200,  
)
seurat_obj <- AddMetaData(seurat_obj, metadata = meta_df)
save(seurat_obj,file="./03_snRNA_qc/MDD/seurat_mdd.Rdata")
# -------------------- 5. quality control --------------------
load("./03_snRNA_qc/MDD/seurat_mdd.Rdata")
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
seurat_obj[["percent.rp"]] <- PercentageFeatureSet(seurat_obj, pattern = "^RP[SL]")
seurat_obj[["percent.hb"]] <- PercentageFeatureSet(seurat_obj, pattern = "^HB[^(P)]")
VlnPlot(seurat_obj, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.5, group.by="qc_group")
# QC following the original study
seurat_v2 <- subset(seurat_obj, subset=qc_group=="Female_v2" & nCount_RNA<25000 & nFeature_RNA>250 & percent.mt<10)
seurat_v3 <- subset(seurat_obj, subset=qc_group=="Female_v3" & nCount_RNA<120000 & nFeature_RNA>350 & percent.mt<10)
seurat_male <- subset(seurat_obj, subset=qc_group=="Male" & nCount_RNA<35000 & nFeature_RNA>350 & percent.mt<10)
seurat_obj_qc <- merge(seurat_v2, y=list(seurat_v3,seurat_male))
# Check cell numbers before and after QC
ncol(seurat_obj)
ncol(seurat_obj_qc)
table(seurat_obj$qc_group)
table(seurat_obj_qc$qc_group)
save(seurat_obj_qc,file="./03_snRNA_qc/MDD/seurat_mdd_qc.Rdata")
# -------------------- 6. Normalization and Dimensionality Reduction --------------------
load(file="./03_snRNA_qc/MDD/seurat_mdd_qc.Rdata")
seurat_obj <- seurat_obj_qc
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 3000)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- Seurat::RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj), npcs=50)#features = VariableFeatures(object = seurat_obj),npcs = 100
# -------------------- 7. Batch processing--------------------
#harmony 
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "sample")
seurat_obj <- JackStraw(seurat_obj, num.replicate = 100)
seurat_obj <- ScoreJackStraw(seurat_obj, dims = 1:20)
JackStrawPlot(seurat_obj, dims = 1:20)
ElbowPlot(seurat_obj, ndims=50, reduction="harmony")
seuratPC=20
# -------------------- 8. Clustering dimension reduction --------------------
seurat_obj <- FindNeighbors(seurat_obj, k.param=30, dims=1:seuratPC, reduction="harmony")
for (res in c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,1)) {
  seurat_obj <- FindClusters(seurat_obj, resolution=res)
}
clustree(seurat_obj@meta.data, prefix="RNA_snn_res.")
px <- 0.7
seurat_obj <- FindClusters(seurat_obj, resolution=px)
## UMAP/tSNE
seurat_obj <- RunUMAP(seurat_obj, dims=1:seuratPC, reduction="harmony")
table(seurat_obj$cell_type)
# -------------------- 9. Add cell annotation information --------------------
split_list <- strsplit(as.character(seurat_obj@meta.data$cell_type), "\\.")
raw_cell_type <- sapply(split_list, function(x) x[1])
sub_cell_type <- sapply(split_list, function(x) x[2])
map_cell_type <- function(raw_type) {
  cell_type_lower <- tolower(as.character(raw_type))
  if (grepl("^exn$", cell_type_lower)) return("Excitatory_neurons")
  if (grepl("^inn$", cell_type_lower)) return("Inhibitory_neurons")
  if (grepl("^oli$", cell_type_lower)) return("Oligodendrocytes")
  if (grepl("^ast$", cell_type_lower)) return("Astrocyte")
  if (grepl("^opc$", cell_type_lower)) return("OPCs")
  if (grepl("^end$", cell_type_lower)) return("Endothelial")
  if (grepl("^mic$", cell_type_lower)) return("Macrophage/Microglia")
  if (grepl("^mix$", cell_type_lower)) return("Mixed/Unknown")
  return(as.character(raw_type))
}
raw_cell_type  <- sapply(raw_cell_type, map_cell_type)
seurat_obj@meta.data$cell.type <- raw_cell_type
seurat_obj@meta.data$sub_cell_type <- sub_cell_type
table(seurat_obj@meta.data$sub_cell_type)
seurat_obj <- JoinLayers(seurat_obj, assay="RNA")
seurat_obj$celltype_short <- factor(
  seurat_obj$cell.type,
  levels = c(
    "Oligodendrocytes",
    "Astrocyte",
    "OPCs",
    "Macrophage/Microglia",
    "Excitatory_neurons",
    "Inhibitory_neurons",
    "Endothelial",
    "Mixed/Unknown"
  ),
  labels = c(
    "Oligo",
    "Astro",
    "OPC",
    "Micro",
    "ExN",
    "InN",
    "Endo",
    "Mixed"
  )
)
save(seurat_obj,file="./03_snRNA_qc/MDD/final_seurat_mdd.Rdata")
