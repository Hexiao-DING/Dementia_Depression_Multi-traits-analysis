#@author: Li Na, SCU, SKLB

# ============================================================
# 01_hdWGCNA_main_DEM.R
# DEM: cell-type-specific hdWGCNA + DME + hub genes
# Exclude Ependymal cell
# ============================================================

library(Seurat)
library(tidyverse)
library(patchwork)
library(WGCNA)
library(hdWGCNA)
library(openxlsx)
library(writexl)

set.seed(12345)

# -------------------- 1. Load data --------------------
load("./03_snRNA_qc/DEM/seurat_ad.Rdata")
seurat_all <- seu.obj
DefaultAssay(seurat_all) <- "RNA"
celltypes <- setdiff(unique(seurat_all$cell.type), "Ependymal cell")
outbase <- "./05_snRNA_hdWGCNA/AD"
dir.create(outbase, recursive=TRUE, showWarnings=FALSE)

# -------------------- 2. Metacells + soft-power plots --------------------
prepare_hdWGCNA <- function(ct){
  ct2 <- gsub("[ /]", "_", ct); outdir <- file.path(outbase,ct2); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  obj <- subset(seurat_all, subset=cell.type==ct)
  obj <- SetupForWGCNA(obj, gene_select="fraction", fraction=0.01, wgcna_name=ct2)
  obj <- MetacellsByGroups(obj, group.by=c("cell.type","sample"), ident.group="cell.type", k=25, max_shared=10, min_cells=50, assay="RNA", slot="counts")
  obj <- NormalizeMetacells(obj)
  obj <- SetDatExpr(obj, group_name=ct, group.by="cell.type", assay="RNA", slot="data")
  obj <- TestSoftPowers(obj, networkType="signed")
  ggsave(file.path(outdir,paste0(ct2,"_softpower.pdf")),wrap_plots(PlotSoftPowers(obj),ncol=2),width=10,height=8)
  save(obj,file=file.path(outdir,paste0(ct2,"_softpower.Rdata")))
}

for(ct in celltypes){cat("Preparing:",ct,"\n"); prepare_hdWGCNA(ct); gc()}

# -------------------- 3. Fill after inspecting *_softpower.pdf --------------------
soft_powers <- c(
  Astrocyte=5,
  Endothelial_cell=5,
  Excitatory_neuron=6,
  Inhibitory_neuron=5,
  Microglia=5,
  Oligodendrocyte=4,
  OPC=5
)

# -------------------- 4. Network + ME + kME + DME --------------------
run_hdWGCNA <- function(ct,soft_power){
  ct2 <- gsub("[ /]","_",ct)
  outdir <- file.path(outbase,ct2)
  load(file.path(outdir,paste0(ct2,"_softpower.Rdata")))
  obj <- ConstructNetwork(obj,soft_power=soft_power,corType="pearson",networkType="signed",TOMType="signed",
                          detectCutHeight=0.995,minModuleSize=50,mergeCutHeight=0.2,
                          tom_outdir=file.path(outdir,"TOM"),tom_name=ct2,overwrite_tom=TRUE,
                          saveIndividualTOMs=FALSE)
  pdf(file.path(outdir,paste0(ct2,"_dendrogram.pdf")),10,6)
  PlotDendrogram(obj,main=paste0(ct," hdWGCNA Dendrogram"))
  dev.off()
  obj <- ModuleEigengenes(obj,assay="RNA",pc_dim=1)
  obj <- ModuleConnectivity(obj,group.by="cell.type",group_name=ct,assay="RNA",slot="data",harmonized=FALSE)
  write.xlsx(GetModules(obj),file.path(outdir,paste0(ct2,"_gene_modules.xlsx")),rowNames=FALSE)
  write.xlsx(GetHubGenes(obj,n_hubs=20),file.path(outdir,paste0(ct2,"_hub_genes_top20.xlsx")),rowNames=FALSE)
  dme <- FindDMEs(obj,barcodes1=colnames(obj)[obj$diagnosis=="DEM"],
                  barcodes2=colnames(obj)[obj$diagnosis=="Control"],
                  features="MEs",harmonized=FALSE,test.use="wilcox",
                  only.pos=FALSE,logfc.threshold=0,min.pct=0)
  dme$Regulation <- ifelse(dme$p_val_adj<0.05 & dme$avg_log2FC>0,"Up",ifelse(dme$p_val_adj<0.05 & dme$avg_log2FC<0,"Down","NS"))
  write_xlsx(dme,file.path(outdir,paste0(ct2,"_DME_DEM_vs_Control.xlsx")))
  save(obj,file=file.path(outdir,paste0(ct2,"_network.Rdata")))
}

# Fill soft_powers first, then run:
for(ct in celltypes){ct2 <- gsub("[ /]","_",ct); cat("Running:",ct," soft power =",soft_powers[ct2],"\n"); run_hdWGCNA(ct,soft_powers[ct2]); gc()}

# -------------------- 5. Combine DME results --------------------
dme_all <- bind_rows(lapply(celltypes,function(ct){
  ct2 <- gsub("[ /]","_",ct); 
  x <- readxl::read_excel(file.path(outbase,ct2,paste0(ct2,"_DME_DEM_vs_Control.xlsx"))); 
  x$cell.type <- ct; x}))
write_xlsx(dme_all,file.path(outbase,"hdWGCNA_all_celltypes_DME_DEM.xlsx"))
write_xlsx(filter(dme_all,p_val_adj<0.05),file.path(outbase,"hdWGCNA_all_celltypes_DME_DEM_sig.xlsx"))
