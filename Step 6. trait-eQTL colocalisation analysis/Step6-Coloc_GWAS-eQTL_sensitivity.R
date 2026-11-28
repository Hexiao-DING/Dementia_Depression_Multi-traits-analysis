#@author: Li Na, SCU, SKLB
# ==================== Packages ====================
library(data.table)
library(coloc)

library(data.table)
library(coloc)

# -------------------- Parameters --------------------
root <- "D:/Projects_data&code/Stage1_bioinformatics_ADandDepression"
out_dir <- file.path(root,"Files/Coloc_results/GWAS_eQTL_allpairs_v7")
tissue_dir <- file.path(out_dir,"by_tissue")
input_file <- file.path(out_dir,"coloc_GWAS_eQTL_all.csv")
sens_dir <- file.path(out_dir,"Sensitivity")
dir.create(sens_dir,recursive=TRUE,showWarnings=FALSE)

p1 <- 1e-4
p2 <- 1e-4
p12 <- 5e-6

# -------------------- Read GWAS-eQTL coloc results --------------------
coloc_all <- fread(input_file)
coloc_sel <- coloc_all[PP.H4>0.7 & grepl("Brain",Tissue,ignore.case=TRUE)]

message("Selected GWAS-eQTL loci: ",nrow(coloc_sel))

# -------------------- Run sensitivity --------------------
for(i in seq_len(nrow(coloc_sel))){
  
  x <- coloc_sel[i]
  
  message("\n==============================")
  message(i," / ",nrow(coloc_sel))
  message("Pair: ",x$Pair)
  message("GWAS: ",x$GWAS)
  message("Tissue: ",x$Tissue)
  message("Gene: ",x$Gene)
  message("Target SNP: ",x$Target_SNP)
  message("PP.H4: ",signif(x$PP.H4,4))
  message("==============================")
  
  # -------------------- Read SNP-level results from original coloc --------------------
  snp_file <- file.path(tissue_dir,paste0(x$Tissue,"_SNP.csv"))
  snp_res <- fread(snp_file)
  
  snp_res <- snp_res[
    Pair==x$Pair &
      GWAS==x$GWAS &
      Tissue==x$Tissue &
      Gene==x$Gene &
      Target_SNP==x$Target_SNP
  ]
  
  # -------------------- Reconstruct coloc object --------------------
  res <- list(
    summary=c(
      nsnps=x$nsnps,
      PP.H0.abf=x$PP.H0,
      PP.H1.abf=x$PP.H1,
      PP.H2.abf=x$PP.H2,
      PP.H3.abf=x$PP.H3,
      PP.H4.abf=x$PP.H4
    ),
    results=snp_res,
    priors=c(
      p1=p1,
      p2=p2,
      p12=p12
    )
  )
  
  class(res) <- c("coloc_abf","list")
  
  # -------------------- Sensitivity plot --------------------
  pdf(
    file.path(
      sens_dir,
      paste0(
        x$Pair,"_",
        x$GWAS,"_",
        x$Tissue,"_",
        x$Gene_ID,"_",
        x$Target_SNP,"_sensitivity.pdf"
      )
    ),
    width=10,
    height=7
  )
  
  sensitivity(
    res,
    rule="H4 > 0.7",
    npoints=100,
    plot.manhattans=TRUE
  )
  
  dev.off()
  
}

message("\nFinished GWAS-eQTL sensitivity analysis.")

