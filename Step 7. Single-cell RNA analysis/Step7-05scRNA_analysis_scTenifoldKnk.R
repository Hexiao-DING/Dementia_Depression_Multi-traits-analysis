#@author: Li Na, SCU, SKLB

# NOTE: The code below uses DEM as an example.
# DEM data
# load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
# AD data (subset)
# load("./03_snRNA_qc/DEM/seurat_ad.Rdata")
# MDD data
# load("./03_snRNA_qc/MDD/final_seurat_mdd.Rdata")
# DEM: Exclude Ependymal cell; MDD: Exclude Mixed/Unknown

set.seed(123)

load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
table(seurat_obj$cell.type, seurat_obj$diagnosis)
target_gene <- "TUFM"#TOMM40/ALDH5A1/TUFM
groups <- c("Control", "DEM")
outdir <- "./07_snRNA_scTenifoldKnk/DEM/TUFM_virtual_KO"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
cell_types <- sort(unique(na.omit(as.character(seurat_obj$cell.type))))
cell_types <- setdiff(cell_types, c("Endothelial cell","Ependymal cell","Microglia","Oligodendrocyte","OPC","Astrocyte"))
cell_types
summary_df <- data.frame()

for(ct in cell_types) {
  message("\n========== ", ct, " ==========")
  ct_dir <- file.path(outdir, gsub("[ /]", "_", ct))
  dir.create(ct_dir, recursive=TRUE, showWarnings=FALSE)
  
  cells_ct <- colnames(seurat_obj)[seurat_obj$cell.type == ct & seurat_obj$diagnosis %in% groups]
  seu_ct <- subset(seurat_obj, cells=cells_ct)
  DefaultAssay(seu_ct) <- "RNA"
  seu_ct <- FindVariableFeatures(seu_ct, selection.method="vst", nfeatures=10000)
  genes <- intersect(unique(c(target_gene, VariableFeatures(seu_ct))), rownames(seu_ct))
  countMat <- GetAssayData(seu_ct, assay="RNA", layer="counts")
  
  for(gr in groups) {
    message("Running: ", ct, " | ", gr)
    gr_dir <- file.path(ct_dir, gr)
    dir.create(gr_dir, recursive=TRUE, showWarnings=FALSE)
    
    cells <- colnames(seu_ct)[seu_ct$diagnosis == gr]
    if(length(cells) < 500) {
      message("Skipped: fewer than 500 cells")
      summary_df <- rbind(summary_df, data.frame(cell.type=ct, diagnosis=gr, nCells=length(cells), status="Skipped"))
      next
    }
    if(length(cells) > 10000) cells <- sample(cells, 10000)
    
    data <- as.matrix(countMat[genes, cells, drop=FALSE])
    result <- scTenifoldKnk(countMatrix=data, gKO=target_gene, qc=TRUE,
                            qc_maxMTratio=0.1, qc_minLibSize=1000,
                            nc_nNet=10, nc_nCells=500, seed=123)
    
    df <- result$diffRegulation
    df <- df[df$gene != target_gene, ]
    write.table(df, file.path(gr_dir, "allDiff.txt"), sep="\t", quote=FALSE, row.names=FALSE)
    write.table(df[df$p.adj < 0.05, ], file.path(gr_dir, "sigDiff.txt"), sep="\t", quote=FALSE, row.names=FALSE)
    saveRDS(result, file=file.path(gr_dir, "result.rds"))
    
    pdf(file.path(gr_dir, "TUFM_plotKO.pdf"), width=9, height=8)
    plotKO(result, gKO=target_gene, annotate=FALSE)
    dev.off()
    
    summary_df <- rbind(summary_df, data.frame(cell.type=ct, diagnosis=gr, nCells=length(cells), status="Success"))
    rm(data, result, df)
    gc()
  }
  rm(seu_ct, countMat)
  gc()
}

write.csv(summary_df, file.path(outdir, "run_summary.csv"), row.names=FALSE)

files <- list.files(outdir, "result.rds$", recursive=TRUE, full.names=TRUE)

for(f in files) {
  result <- readRDS(f)
  df <- subset(result$diffRegulation, gene != target_gene)
  write.csv(df, file.path(dirname(f), "allDiff.csv"), row.names=FALSE)
  write.csv(subset(df, p.adj < 0.05), file.path(dirname(f), "sigDiff.csv"), row.names=FALSE)
}
