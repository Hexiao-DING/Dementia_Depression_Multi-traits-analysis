#@author: Li Na, SCU, SKLB

# ============================================================
# Coloc: MTAG-based pairwise colocalization
# ============================================================
library(data.table)
library(coloc)

# -------------------- 1. Parameters --------------------

root <- "D:/Projects_data&code/Stage1_bioinformatics_ADandDepression"

mtag_dir <- file.path(root,"Files/MTAG_results")
gwas_dir <- file.path(root,"Data/GWAS/Final_processed_data")
fuma_dir <- file.path(root,"Files/Results/FUMA")
out_dir <- file.path(root,"Files/Coloc_results/Raw_coloc_results")

dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)


# trait type
trait_type <- c(
  DD="cc",
  DEM="cc",
  MDD="cc",
  MADD="cc",
  AD="cc",
  CP="quant",
  FD="cc",
  UD="cc",
  VD="cc",
  LBD="cc"
)


# original GWAS files
summary_files <- c(
  DD="DDsummary.txt",
  DEM="DEMsummary.txt",
  MDD="MDDsummary.txt",
  MADD="MADDsummary.txt",
  AD="ADsummary.txt",
  CP="CPsummary.txt",
  FD="FDsummary.txt",
  UD="UDsummary.txt",
  VD="VDsummary.txt",
  LBD="LBDsummary.txt"
)



# -------------------- 2. Analysis pairs --------------------
analysis_list <- list(
  #DD_DEM=list(traits=c("DD","DEM"),fuma=c("FUMA_results_D_DD.csv")),
  #MDD_DEM=list(traits=c("MDD","DEM"),fuma=c("FUMA_results_D_MDD.csv","FUMA_results_MDD_D.csv")),
  #MADD_DEM=list(traits=c("MADD","DEM"),fuma=c("FUMA_results_D_MD.csv","FUMA_results_MD_D.csv")),
  
  #DD_AD=list(traits=c("DD","AD"),fuma=c("FUMA_results_AD_DD.csv","FUMA_results_DD_AD.csv")),
  #MDD_AD=list(traits=c("MDD","AD"),fuma=c("FUMA_results_AD_MDD.csv","FUMA_results_MDD_AD.csv")),
  #MADD_AD=list(traits=c("MADD","AD"),fuma=c("FUMA_results_AD_MD.csv")),
  
  DD_CP=list(traits=c("DD","CP"),fuma=c("FUMA_results_CP_DD.csv")),
  MDD_CP=list(traits=c("MDD","CP"),fuma=c("FUMA_results_CP_MDD.csv","FUMA_results_MDD_CP.csv")),
  MADD_CP=list(traits=c("MADD","CP"),fuma=c("FUMA_results_CP_MD.csv","FUMA_results_MD_CP.csv")),
  
  #DD_FD=list(traits=c("DD","FD"),fuma=c("FUMA_results_FD_DD.csv")),
  #MDD_FD=list(traits=c("MDD","FD"),fuma=c("FUMA_results_FD_MDD.csv","FUMA_results_MDD_FD.csv")),
  
  #DD_UD=list(traits=c("DD","UD"),fuma=c("FUMA_results_UD_DD.csv")),
  #MDD_UD=list(traits=c("MDD","UD"),fuma=c("FUMA_results_UD_MDD.csv","FUMA_results_MDD_UD.csv")),
  #MADD_UD=list(traits=c("MADD","UD"),fuma=c("FUMA_results_UD_MD.csv")),
  
  DD_VD=list(traits=c("DD","VD"),fuma=c("FUMA_results_VD_DD.csv","FUMA_results_DD_VD.csv")),
  MDD_VD=list(traits=c("MDD","VD"),fuma=c("FUMA_results_VD_MDD.csv","FUMA_results_MDD_VD.csv")),
  MADD_VD=list(traits=c("MADD","VD"),fuma=c("FUMA_results_VD_MD.csv")),
  
  DD_LBD=list(traits=c("DD","LBD"),fuma=c("FUMA_results_LBD_DD.csv")),
  MDD_LBD=list(traits=c("MDD","LBD"),fuma=c("FUMA_results_LBD_MDD.csv","FUMA_results_MDD_LBD.csv")),
  MADD_LBD=list(traits=c("MADD","LBD"),fuma=c("FUMA_results_LBD_MD.csv"))
)

# -------------------- 3. Functions --------------------

get_target_snps <- function(files){
  
  if(length(files)==1){
    
    df <- read.csv(file.path(fuma_dir,files[1]),stringsAsFactors=FALSE)
    
  }else{
    
    df <- rbind(
      read.csv(file.path(fuma_dir,files[1]),stringsAsFactors=FALSE),
      read.csv(file.path(fuma_dir,files[2]),stringsAsFactors=FALSE)
    )
    
  }
  
  unique(df[df$Signal.type=="Top","SNP"])
}



# -------------------- 4. Coloc function --------------------

run_coloc <- function(pair){
  
  trait1 <- pair$traits[1]
  trait2 <- pair$traits[2]
  fuma_file <- pair$fuma
  
  folder <- file.path(mtag_dir,paste0(trait1,"_",trait2))
  
  gwas1 <- fread(file.path(folder,"mtag_results_trait_1.txt"))
  gwas2 <- fread(file.path(folder,"mtag_results_trait_2.txt"))
  
  origin1 <- fread(file.path(gwas_dir,summary_files[trait1]))
  origin2 <- fread(file.path(gwas_dir,summary_files[trait2]))
  
  target_snps <- get_target_snps(fuma_file)
  
  
  results <- list()
  snp_results <- list()
  
  
  for(target_snp in target_snps){
    
    
    # target SNP position
    pos1 <- gwas1[SNP==target_snp,.(CHR,BP)]
    pos2 <- gwas2[SNP==target_snp,.(CHR,BP)]
    
    if(nrow(pos1)==0 | nrow(pos2)==0) next
    
    
    
    # +/-200 kb region
    
    g1 <- gwas1[
      CHR==pos1$CHR &
        BP>=pos1$BP-200000 &
        BP<=pos1$BP+200000
    ]
    
    g2 <- gwas2[
      CHR==pos2$CHR &
        BP>=pos2$BP-200000 &
        BP<=pos2$BP+200000
    ]
    
    
    # SNP union
    
    dat <- data.table(SNP=unique(union(g1$SNP,g2$SNP)))
    
    
    
    # -------------------- Original GWAS check --------------------
    
    check1 <- merge(dat,origin1[,.(SNP,pval)],by="SNP",all.x=TRUE)
    check2 <- merge(dat,origin2[,.(SNP,pval)],by="SNP",all.x=TRUE)
    
    
    if(min(check1$pval,na.rm=TRUE)>5e-4 &
       min(check2$pval,na.rm=TRUE)>5e-4) next
    
    
    
    # -------------------- MTAG beta/se --------------------
    
    dat <- merge(
      dat,
      g1[,.(SNP,beta1=mtag_beta,se1=mtag_se)],
      by="SNP"
    )
    
    dat <- merge(
      dat,
      g2[,.(SNP,beta2=mtag_beta,se2=mtag_se)],
      by="SNP"
    )
    
    
    dat <- dat[complete.cases(dat)]
    
    if(nrow(dat)<2) next
    
    
    
    # -------------------- coloc input --------------------
    
    D1 <- list(snp=dat$SNP,beta=dat$beta1,varbeta=dat$se1^2,type=trait_type[[trait1]])
    D2 <- list(snp=dat$SNP,beta=dat$beta2,varbeta=dat$se2^2,type=trait_type[[trait2]])
    
    
    if(trait1=="CP") D1$sdY <- 1
    if(trait2=="CP") D2$sdY <- 1
    
    
    
    # -------------------- coloc --------------------
    
    coloc_res <- coloc.abf(
      D1,
      D2,
      p1=1e-4,
      p2=1e-4,
      p12=5e-6
    )
    
    
    top <- coloc_res$results[which.max(coloc_res$results$SNP.PP.H4),]
    
    
    results[[target_snp]] <- data.table(
      SNP=target_snp,
      CHR=pos1$CHR,
      BP=pos1$BP,
      Traits=paste(trait1,trait2,sep=", "),
      nsnps=coloc_res$summary["nsnps"],
      PP.H0=coloc_res$summary["PP.H0.abf"],
      PP.H1=coloc_res$summary["PP.H1.abf"],
      PP.H2=coloc_res$summary["PP.H2.abf"],
      PP.H3=coloc_res$summary["PP.H3.abf"],
      PP.H4=coloc_res$summary["PP.H4.abf"],
      candidate_snp=top$snp,
      candidate_snp_PP=top$SNP.PP.H4
    )
    
    
    tmp <- as.data.table(coloc_res$results)
    tmp[,target_snp:=target_snp]
    
    snp_results[[target_snp]] <- tmp
    
  }
  
  
  list(
    summary=rbindlist(results,fill=TRUE),
    SNP=rbindlist(snp_results,fill=TRUE)
  )
  
}
# -------------------- 5. Run all pairs --------------------

for(name in names(analysis_list)){
  
  message("Running: ",name)
  
  res <- run_coloc(analysis_list[[name]])
  
  fwrite(res$summary,file.path(out_dir,paste0("coloc_",name,".csv")))
  fwrite(res$SNP,file.path(out_dir,paste0("coloc_",name,"_SNP.csv")))
  
}

