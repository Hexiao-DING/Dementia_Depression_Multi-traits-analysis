# ============================================================
# Coloc sensitivity analysis
# ============================================================

library(data.table)
library(coloc)


library(data.table)
library(coloc)

# -------------------- Parameters --------------------
root <- "D:/Projects_data&code/Stage1_bioinformatics_ADandDepression"
mtag_dir <- file.path(root,"Files/MTAG_results")
out_dir <- file.path(root,"Files/Coloc_results/Sensitivity")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)

# -------------------- Trait type --------------------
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

# -------------------- Target SNPs --------------------
# 每个 Trait-Trait pair 对应一组 Target SNP
analysis_list <- list(
  
  MADD_CP = list(
    trait1="MADD",
    trait2="CP",
    snps=snp_list <- c(
      "rs4314918", "rs1831539", "rs7414744", "rs9436866", "rs12128707",
      "rs3128341", "rs1144593", "rs112780312", "rs6732160", "rs7604885",
      "rs12635303", "rs6550835", "rs73078305", "rs56306491", "rs2352974",
      "rs4434138", "rs111246959", "rs34811474", "rs11725311", "rs13135092",
      "rs2726513", "rs13163336", "rs41352752", "rs4342312", "rs2073526",
      "rs45527431", "rs34832585", "rs6928545", "rs1906252", "rs9384679",
      "rs39302", "rs17151739", "rs1043595", "rs2737339", "rs4976976",
      "rs2721173", "rs11191116", "rs12772375", "rs7943167", "rs4937860",
      "rs10875914", "rs11168951", "rs7999524", "rs1862451", "rs72793812",
      "rs112494684", "rs35258073", "rs11662271", "rs34417222", "rs136554",
      "rs62236533", "rs148537066", "rs5751191"
    )
  ),
  
  DD_CP = list(
   trait1="DD",
   trait2="CP",
     snps=c("rs11678980", "rs45527431", "rs34832585", "rs4937860")
   ),
  
  MDD_CP = list(
    trait1="MDD",
    trait2="CP",
    snps=c(
      "rs34991172", "rs2073526", "rs45527431", "rs34832585"
    )
  ),
  
  DD_DEM = list(
    trait1="DD",
    trait2="DEM",
    snps=c(
      "rs2682565", "rs204539", "rs55950804", "rs28410042", "rs1235381",
      "rs80257887", "rs34353535", "rs113571662", "rs12984807", "rs865864",
      "rs62118220", "rs76670936", "rs112980664", "rs149553138", "rs8113514",
      "rs2627645", "rs632235", "rs183336979", "rs111926177", "rs117255977",
      "rs344812", "rs364755", "rs344819", "rs7255770", "rs3843743",
      "rs50871", "rs76692930", "rs34231843", "rs202063629", "rs41542613",
      "rs12610995", "rs10416517", "rs7246915", "rs10156", "rs74253367",
      "rs4500861", "rs7259298", "rs11083773", "rs6509227", "rs73050374",
      "rs11666698"
    )
  ),
  
  MADD_DEM = list(
    trait1="MADD",
    trait2="DEM",
    snps=c(
      "rs368745", "rs400058", "rs2356338", "rs8100565", "rs75150521",
      "rs11669713", "rs73039682", "rs57014690", "rs204539", "rs55950804",
      "rs1865387", "rs1235381", "rs80257887", "rs34353535", "rs72626213",
      "rs113571662", "rs12984807", "rs846890", "rs865864", "rs62118220",
      "rs846866", "rs56261258", "rs56210316", "rs76670936", "rs2119660",
      "rs13346314", "rs75599500", "rs2967668", "rs28399637", "rs419010",
      "rs77196615", "rs6859", "rs11669338", "rs118170342", "rs1038026",
      "rs7412", "rs138235833", "rs204483", "rs7247707", "rs62117257",
      "rs60239918", "rs4803797", "rs139713267", "rs41542613", "rs12610995",
      "rs7246915", "rs10156", "rs116504986", "rs2341635", "rs7257625",
      "rs73042235", "rs11669138", "rs117464675", "rs16980385"
    )
  ),
  
  MDD_DEM = list(
    trait1="MDD",
    trait2="DEM",
    snps=c("rs12150984", "rs2119660")
  ),
  
  MADD_LBD = list(
    trait1="MADD",
    trait2="LBD",
    snps=c(
      "rs157580", "rs769449", "rs1081105"
    )
  ),
  
  MADD_UD = list(
    trait1="MADD",
    trait2="UD",
    snps=c(
      "rs1135062", "rs10407755", "rs143459034", "rs4803766", "rs6859",
      "rs157580", "rs429358", "rs1065853", "rs7247707", "rs147188206",
      "rs60239918", "rs3178166"
    )
  ),
  
  MADD_VD = list(
    trait1="MADD",
    trait2="VD",
    snps=c(
      "rs157580", "rs429358", "rs147188206"
    )
  )
  
)

# -------------------- Run sensitivity --------------------
for(pair_name in names(analysis_list)){
  
  trait1 <- analysis_list[[pair_name]]$trait1
  trait2 <- analysis_list[[pair_name]]$trait2
  target_snps <- analysis_list[[pair_name]]$snps
  
  message("\n==============================")
  message("Running: ",pair_name)
  message("Traits: ",trait1," vs ",trait2)
  message("Target SNPs: ",length(target_snps))
  message("==============================")
  
  # -------------------- Read MTAG --------------------
  folder <- file.path(mtag_dir,paste0(trait1,"_",trait2))
  gwas1 <- fread(file.path(folder,"mtag_results_trait_1.txt"))
  gwas2 <- fread(file.path(folder,"mtag_results_trait_2.txt"))
  
  for(target_snp in target_snps){
    
    message("  Sensitivity: ",target_snp)
    
    # -------------------- Target SNP position --------------------
    pos1 <- gwas1[SNP==target_snp,.(CHR,BP)][1]
    pos2 <- gwas2[SNP==target_snp,.(CHR,BP)][1]
    
    # -------------------- ±200 kb region --------------------
    g1 <- gwas1[CHR==pos1$CHR & BP>=pos1$BP-200000 & BP<=pos1$BP+200000]
    g2 <- gwas2[CHR==pos2$CHR & BP>=pos2$BP-200000 & BP<=pos2$BP+200000]
    
    # -------------------- SNP union --------------------
    dat <- data.table(SNP=unique(union(g1$SNP,g2$SNP)))
    dat <- merge(dat,g1[,.(SNP,BP,beta1=mtag_beta,se1=mtag_se)],by="SNP")
    dat <- merge(dat,g2[,.(SNP,beta2=mtag_beta,se2=mtag_se)],by="SNP")
    dat <- dat[complete.cases(dat)]
    
    if(nrow(dat)<2){
      message("    SKIP: fewer than 2 complete SNPs")
      next
    }
    
    # -------------------- coloc input --------------------
    D1 <- list(snp=dat$SNP,position=dat$BP,beta=dat$beta1,varbeta=dat$se1^2,type=trait_type[trait1])
    D2 <- list(snp=dat$SNP,position=dat$BP,beta=dat$beta2,varbeta=dat$se2^2,type=trait_type[trait2])
    if(trait1=="CP") D1$sdY <- 1
    if(trait2=="CP") D2$sdY <- 1
    
    # -------------------- coloc --------------------
    res <- coloc.abf(D1,D2,p1=1e-4,p2=1e-4,p12=5e-6)
    message("    nsnps=",res$summary["nsnps"],"; PP.H4=",signif(res$summary["PP.H4.abf"],4))
    
    # -------------------- One PDF per Target SNP --------------------
    pdf(file.path(out_dir,paste0(pair_name,"_",target_snp,"_sensitivity.pdf")),width=10,height=7)
    sensitivity(res,rule="H4 > 0.7",npoints=100,plot.manhattans=TRUE)
    dev.off()
    
  }
  
  message("Finished: ",pair_name)
}

dev.off()
