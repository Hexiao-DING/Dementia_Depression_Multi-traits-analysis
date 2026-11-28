#@author: Li Na, SCU, SKLB

# NOTE: The code below uses DEM as an example.
# DEM data
# load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
# AD data (subset)
# load("./03_snRNA_qc/DEM/seurat_ad.Rdata")
# MDD data
# load("./03_snRNA_qc/MDD/final_seurat_mdd.Rdata")
# DEM: Exclude Ependymal cell; MDD: Exclude Mixed/Unknown

# ============================================================
# ========================= 1.MAST ===========================
# ============================================================
load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
seurat_obj <- seu.obj
DefaultAssay(seurat_obj) <- "RNA"
Idents(seurat_obj) <- "cell.type"
save(seurat_obj,file="./03_snRNA_qc/DEM/seurat_dem.Rdata")
celltypes <- unique(seurat_obj$cell.type[seurat_obj$cell.type != "Ependymal cell"])
celltypes
markers <- lapply(celltypes, function(ct) {
  FindMarkers(
    object = seurat_obj,
    ident.1 = "DEM",
    ident.2 = "Control",
    group.by = "diagnosis",
    subset.ident = ct,
    assay = "RNA",
    slot = "data",
    test.use = "MAST",
    latent.vars = c("sex", "nFeature_RNA"),
    min.pct = 0.1,
    logfc.threshold = 0,
    only.pos = FALSE
  )
})
names(markers) <- celltypes
save(markers,file="./04_snRNA_DGE/DEM/MAST_dem.Rdata")
load(file="./04_snRNA_DGE/DEM/MAST_dem.Rdata")
head(markers, 10)
markers_out <- lapply(markers, function(x) {
  x$gene <- rownames(x)
  x$Regulation <- ifelse(x$p_val_adj<0.05 & x$avg_log2FC>=0.25, "Up",
                         ifelse(x$p_val_adj<0.05 & x$avg_log2FC<=-0.25, "Down", "NS"))
  x
})
names(markers_out) <- gsub("/", "_", names(markers_out), fixed=TRUE)
names(markers_out)
write_xlsx(markers_out, "./04_snRNA_DGE/DEM/MAST_allDEGs_DEM.xlsx")

# ============================================================
# ========================= 2.muscat =========================
# ============================================================
load(file='./03_snRNA_qc/DEM/seurat_dem.Rdata')
seurat_obj <- seu.obj
DefaultAssay(seurat_obj)
table(seurat_obj$diagnosis)
table(seurat_obj$cell.type)
table(seurat_obj$sex, useNA="ifany")
length(unique(seurat_obj$sample))
Layers(seurat_obj[["RNA"]])
obj <- seurat_obj
DefaultAssay(obj) <- "RNA"
obj <- obj[rowSums(GetAssayData(obj,layer="counts")>0)>10,]
sce <- as.SingleCellExperiment(obj)
sce <- prepSCE(
  sce,
  kid="cell.type",
  gid="diagnosis",
  sid="sample",
  drop=FALSE
)
sce <- sce[,sce$cluster_id!="Ependymal cell"]
sce$cluster_id <- droplevels(sce$cluster_id)
# pseudobulk aggregation
pb <- aggregateData(
  sce,
  assay="counts",
  fun="sum",
  by=c("cluster_id","sample_id")
)
# sample-level information
ei <- metadata(sce)$experiment_info
ei$group_id <- factor(ei$group_id,levels=c("Control","DEM"))
sex_info <- unique(data.frame(
  sample_id=as.character(sce$sample_id),
  sex=as.character(sce$sex)
))
ei$sex <- sex_info$sex[match(ei$sample_id,sex_info$sample_id)]
ei$sex <- factor(ei$sex,levels=c("F","M"))
# design matrix
mm <- model.matrix(~0+group_id+sex,data=ei)
rownames(mm) <- ei$sample_id
contrast <- makeContrasts(
  DEMvsControl=group_idDEM-group_idControl,
  levels=mm
)
# differential state analysis
res <- pbDS(
  pb,
  method="edgeR",
  design=mm,
  contrast=contrast,
  min_cells=10,
  filter="both",
  verbose=FALSE
)
group_ALL <- bind_rows(res$table[[1]])
write.csv(group_ALL,"./04_snRNA_DGE/DEM/muscat_allDEGs_DEM.csv",row.names=FALSE)
