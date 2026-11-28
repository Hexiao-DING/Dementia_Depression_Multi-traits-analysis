#@author: Li Na, SCU, SKLB

# NOTE: The code below uses DEM as an example.
# ============================================================
# ========================= hdWGCNA =========================
# ============================================================
# DEM: Exclude Ependymal cell; MDD: Exclude Mixed/Unknown
set.seed(12345)

# -------------------- 1. Load data --------------------
load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
# AD data (subset)
# load("./03_snRNA_qc/DEM/seurat_ad.Rdata")
# MDD data
# load("./03_snRNA_qc/MDD/final_seurat_mdd.Rdata")
seurat_all <- seu.obj
DefaultAssay(seurat_all) <- "RNA"
# DEM: exclude Ependymal cell
celltypes <- setdiff(unique(seurat_all$cell.type), "Ependymal cell")
# MDD: exclude Mixed/Unknown
# celltypes <- setdiff(unique(seurat_all$cell.type), "Mixed/Unknown")
outbase <- "./05_snRNA_hdWGCNA/DEM"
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
#For subset AD data, the parameters are follows:
#soft_powers <- c(Astrocyte=4,Endothelial_cell=10,Excitatory_neuron=6,Inhibitory_neuron=5,Microglia=3,Oligodendrocyte=4,OPC=4)
#For MDD data, the parameters are follows:
#soft_powers <- c(Astrocyte=6,Endothelial=5,Excitatory_neurons=5,Inhibitory_neurons=4,Macrophage_Microglia=4,Oligodendrocytes=6,OPCs=6)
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
  write_xlsx(dme,file.path(outdir,paste0(ct2,"_DEM_vs_Control.xlsx")))
  save(obj,file=file.path(outdir,paste0(ct2,"_network.Rdata")))
}

# Fill soft_powers first, then run:
for(ct in celltypes){ct2 <- gsub("[ /]","_",ct); cat("Running:",ct," soft power =",soft_powers[ct2],"\n"); run_hdWGCNA(ct,soft_powers[ct2]); gc()}

# -------------------- 5. Combine DME results --------------------
dme_all <- bind_rows(lapply(celltypes,function(ct){
  ct2 <- gsub("[ /]","_",ct); 
  x <- readxl::read_excel(file.path(outbase,ct2,paste0(ct2,"_DME_vs_Control.xlsx"))); 
  x$cell.type <- ct; x}))
write_xlsx(dme_all,file.path(outbase,"hdWGCNA_all_celltypes_DME.xlsx"))
write_xlsx(filter(dme_all,p_val_adj<0.05),file.path(outbase,"hdWGCNA_all_celltypes_DME_sig.xlsx"))

# ============================================================
# =================== hdWGCNA-preservation ===================
# ============================================================
load("./03_snRNA_qc/DEM/seurat_dem.Rdata")
seurat_all <- seu.obj
DefaultAssay(seurat_all) <- "RNA"
celltypes <- setdiff(unique(seurat_all$cell.type), "Ependymal cell")
outbase <- "./05_snRNA_hdWGCNA/DEM/Preservation_Control_to_DEM"
dir.create(outbase,recursive=TRUE,showWarnings=FALSE)
# -------------------- 1. Control reference: metacells + soft-power plots --------------------
prepare_reference <- function(ct){
  ct2 <- gsub("[ /]","_",ct); outdir <- file.path(outbase,ct2); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  ref <- subset(seurat_all,subset=cell.type==ct & diagnosis=="Control")
  ref_name <- paste0(ct2,"_Control")
  ref <- SetupForWGCNA(ref,gene_select="fraction",fraction=0.01,wgcna_name=ref_name)
  ref <- MetacellsByGroups(ref,group.by=c("cell.type","sample"),ident.group="cell.type",k=25,max_shared=10,min_cells=50,assay="RNA",slot="counts")
  ref <- NormalizeMetacells(ref)
  ref <- SetDatExpr(ref,group_name=ct,group.by="cell.type",assay="RNA",slot="data")
  ref <- TestSoftPowers(ref,networkType="signed")
  ggsave(file.path(outdir,paste0(ct2,"_Control_softpower.pdf")),wrap_plots(PlotSoftPowers(ref),ncol=2),width=10,height=8)
  save(ref,file=file.path(outdir,paste0(ct2,"_Control_softpower.Rdata")))
}
for(ct in celltypes){
  cat("Control soft power:",ct,"\n")
  prepare_reference(ct)
  gc()
  }
# -------------------- 2. Fill after inspecting Control soft-power PDFs --------------------
pres_soft_powers <- c(
  Astrocyte=3,
  Endothelial_cell=22,
  Excitatory_neuron=4,
  Inhibitory_neuron=5,
  Microglia=6,
  Oligodendrocyte=2,
  OPC=3
)#The parameters of AD are the same
#For MDD data, the parameters are follows:
#soft_powers <- c(Astrocyte=6,Endothelial=7,Excitatory_neurons=5,Inhibitory_neurons=5,Macrophage_Microglia=7,Oligodendrocytes=6,OPCs=6)
# -------------------- 3. Control -> DEM preservation --------------------
run_preservation <- function(ct,soft_power){
  ct2 <- gsub("[ /]","_",ct) 
  outdir <- file.path(outbase,ct2)
  load(file.path(outdir,paste0(ct2,"_Control_softpower.Rdata")))
  ref_name <- paste0(ct2,"_Control")
  proj_name <- paste0(ct2,"_DEM_projected")
  pres_name <- paste0("Control_to_DEM_",ct2)
  ref <- ConstructNetwork(ref,soft_power=soft_power,corType="pearson",networkType="signed",TOMType="signed",detectCutHeight=0.995,minModuleSize=50,mergeCutHeight=0.2,tom_outdir=file.path(outdir,"TOM_Control"),tom_name=ref_name,overwrite_tom=TRUE)
  ref <- ModuleEigengenes(ref,assay="RNA",pc_dim=1)
  ref <- ModuleConnectivity(ref,group.by="cell.type",group_name=ct,assay="RNA",slot="data",harmonized=FALSE)
  query <- subset(seurat_all,subset=cell.type==ct & diagnosis=="DEM")
  query <- SetupForWGCNA(query,features=GetWGCNAGenes(ref),wgcna_name=proj_name)
  query <- MetacellsByGroups(query,group.by=c("cell.type","sample"),ident.group="cell.type",k=25,max_shared=10,min_cells=50,assay="RNA",slot="counts")
  query <- NormalizeMetacells(query)
  query <- ProjectModules(query,seurat_ref=ref,wgcna_name=ref_name,wgcna_name_proj=proj_name,assay="RNA")
  ref <- SetDatExpr(ref,group_name=ct,group.by="cell.type",assay="RNA",slot="data",use_metacells=TRUE)
  query <- SetDatExpr(query,group_name=ct,group.by="cell.type",assay="RNA",slot="data",use_metacells=TRUE)
  query <- ModulePreservation(query,seurat_ref=ref,name=pres_name,verbose=3,n_permutations=250)
  mp <- GetModulePreservation(query,pres_name)
  write.xlsx(mp$Z,file.path(outdir,paste0(ct2,"_preservation_Z.xlsx")),rowNames=TRUE)
  write.xlsx(mp$obs,file.path(outdir,paste0(ct2,"_preservation_observed.xlsx")),rowNames=TRUE)
  ggsave(file.path(outdir,paste0(ct2,"_preservation_summary.pdf")),
         wrap_plots(PlotModulePreservation(query,pres_name,statistics="summary"),ncol=2),width=10,height=5)
  ggsave(file.path(outdir,paste0(ct2,"_preservation_all.pdf")),
         wrap_plots(PlotModulePreservation(query,pres_name,statistics="all",plot_labels=FALSE),ncol=6),width=18,height=10)
  save(ref,query,file=file.path(outdir,paste0(ct2,"_Control_to_DEM_preservation.Rdata")))
}

# Fill pres_soft_powers first, then run:
for(ct in celltypes){
  ct2 <- gsub("[ /]","_",ct)
  cat("Preservation:",ct," soft power =",pres_soft_powers[ct2],"\n")
  run_preservation(ct,pres_soft_powers[ct2])
  gc()}
