#@author: Li Na, SCU, SKLB

# ============================================================
# MTAG GWAS - GTEx v7 allpairs eQTL colocalization (GRCh37)
# All 48 tissues; each GWAS x tissue x gene tested separately
# ============================================================

library(data.table)
library(coloc)
library(DBI)
library(duckdb)
# -------------------- 1. Parameters --------------------
root <- "D:/Projects_data&code/Stage1_bioinformatics_ADandDepression"
mtag_dir <- file.path(root,"Files/MTAG_results")
trait_dir <- file.path(root,"Files/Coloc_results/Raw_coloc_results")
eqtl_dir <- "Z:/Downloads"
tar_file <- file.path(eqtl_dir,"GTEx_Analysis_v7_eQTL_all_associations.tar.gz")
allpairs_dir <- file.path(eqtl_dir,"GTEx_v7_allpairs")
out_dir <- file.path(root,"Files/Coloc_results/GWAS_eQTL_allpairs_v7")
tissue_dir <- file.path(out_dir,"by_tissue")

selected_pairs <- c("DD_DEM","MADD_DEM","DD_CP","MDD_CP","MADD_CP","MADD_UD","DD_VD","MADD_VD","MADD_LBD")

# The nine phenotype pairs listed above were analyzed using coloc.abf().
# SRD–dementia (MDD_DEM in the original filenames) was analyzed separately
# using a NumPy implementation of the approximate Bayes factor framework.
# Two candidate SNPs (rs8106922 and rs405509) met the stage-1 PP.H4 >= 0.70
# criterion and were evaluated against all 48 GTEx v7 tissues.
#
# The same genomic window, association priors and effect-size priors were used.
# The Python implementation was validated against the existing coloc.abf()
# results for rs8106922 in MADD_DEM.
#
# See Step6-Coloc_SRD-DEM.py for the supplementary analysis and final merging.


window <- 200000
min_trait_pp <- 0.7
p1 <- 1e-4; p2 <- 1e-4; p12 <- 5e-6
sdY_CP <- 1
sdY_eQTL <- 1
save_snp_level <- TRUE
snp_level_min_pp <- 0.7  # Save per-SNP details for stronger H4 loci; set 0 for all tests

dir.create(allpairs_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(tissue_dir,recursive=TRUE,showWarnings=FALSE)

# -------------------- 2. Match GRCh37 variants --------------------
# A1/A2 order may differ from GTEx REF/ALT; for SNVs, also allow strand complement.
# The sign of beta is not used in coloc.abf's ABF, but allele matching must identify the same variant.
make_variant_map <- function(d) {
  d <- d[!is.na(mtag_beta) & !is.na(mtag_se) & mtag_se>0 & !is.na(A1) & !is.na(A2)]
  chr <- sub("^chr","",as.character(d$CHR)); a <- toupper(d$A1); b <- toupper(d$A2)
  ids <- list(paste(chr,d$BP,a,b,"b37",sep="_"),paste(chr,d$BP,b,a,"b37",sep="_"))
  good <- a %chin% c("A","C","G","T") & b %chin% c("A","C","G","T")
  if(any(good)) {
    ac <- chartr("ACGT","TGCA",a[good]); bc <- chartr("ACGT","TGCA",b[good])
    ids[[3]] <- paste(chr[good],d$BP[good],ac,bc,"b37",sep="_")
    ids[[4]] <- paste(chr[good],d$BP[good],bc,ac,"b37",sep="_")
  }
  base <- data.table(SNP=d$SNP,BP=d$BP,beta=d$mtag_beta,se=d$mtag_se)
  ans <- rbindlist(list(copy(base)[,variant_id:=ids[[1]]],copy(base)[,variant_id:=ids[[2]]],
                        if(any(good)) copy(base[good])[,variant_id:=ids[[3]]],
                        if(any(good)) copy(base[good])[,variant_id:=ids[[4]]]),fill=TRUE)
  ambiguous <- ans[,.(n_rs=uniqueN(SNP)),by=variant_id][n_rs>1,variant_id]
  unique(ans[!variant_id %in% ambiguous],by="variant_id")
}

# -------------------- 3. Read trait-trait candidate regions --------------------
loci <- list()
for(pair in selected_pairs) {
  summary_file <- file.path(trait_dir,paste0("coloc_",pair,".csv"))
  if(!file.exists(summary_file) || file.size(summary_file)==0) {message("Skipping empty/missing trait-trait result: ",pair); next}
  targets <- unique(fread(summary_file)[PP.H4>=min_trait_pp & !is.na(candidate_snp),candidate_snp])
  if(!length(targets)) next
  traits <- strsplit(pair,"_",fixed=TRUE)[[1]]
  folder <- file.path(mtag_dir,pair)
  cols <- c("SNP","CHR","BP","A1","A2","mtag_beta","mtag_se")
  g1 <- fread(file.path(folder,"mtag_results_trait_1.txt"),select=cols)
  g2 <- fread(file.path(folder,"mtag_results_trait_2.txt"),select=cols)
  for(target in targets) {
    pos <- rbind(g1[SNP==target,.(CHR,BP)],g2[SNP==target,.(CHR,BP)])
    if(!nrow(pos)) next
    chr <- sub("^chr","",as.character(pos$CHR[1])); bp <- as.integer(pos$BP[1])
    d1 <- g1[sub("^chr","",as.character(CHR))==chr & between(BP,bp-window,bp+window)]
    d2 <- g2[sub("^chr","",as.character(CHR))==chr & between(BP,bp-window,bp+window)]
    loci[[length(loci)+1L]] <- list(pair=pair,traits=traits,target=target,chr=chr,bp=bp,
                                    gwas=list(make_variant_map(d1),make_variant_map(d2)))
  }
  message("Selected ",length(targets)," target SNPs: ",pair)
  rm(g1,g2); gc(FALSE)
}
if(!length(loci)) stop("No candidate SNPs found. Check stage-1 coloc filenames and min_trait_pp.")

# A locus ID and every compatible variant ID; each tissue allpairs file is scanned once.
wanted <- rbindlist(lapply(seq_along(loci),function(i) data.table(locus_id=i,variant_id=unique(c(loci[[i]]$gwas[[1]]$variant_id,loci[[i]]$gwas[[2]]$variant_id)))))
wanted <- unique(wanted,by=c("locus_id","variant_id"))
message("Total candidate regions: ",length(loci),"; variant keys: ",nrow(wanted))

# -------------------- 4. Extract GTEx v7 allpairs (once) --------------------
files <- list.files(allpairs_dir,pattern="\\.allpairs\\.txt\\.gz$",recursive=TRUE,full.names=TRUE)
if(length(unique(basename(files)))<48L) {
  if(!file.exists(tar_file)) stop("GTEx v7 archive not found; set tar_file or allpairs_dir to the correct location.")
  message("Extracting the 187-GB archive ONCE; allow ~200 GB extra free disk space and substantial time.")
  utils::untar(tar_file,exdir=allpairs_dir,tar="internal")
  files <- list.files(allpairs_dir,pattern="\\.allpairs\\.txt\\.gz$",recursive=TRUE,full.names=TRUE)
}
files <- files[!duplicated(basename(files))]
if(length(files)!=48L) stop("Expected 48 GTEx v7 tissue allpairs files; found ",length(files),". Confirm complete extraction.")
tissues <- sub("\\.allpairs\\.txt\\.gz$","",basename(files))
ord <- order(tissues); tissues <- tissues[ord]; files <- files[ord]

# -------------------- 5. All tissues: GWAS x Gene coloc --------------------
db_file <- file.path(out_dir,"_temporary_eQTL.duckdb")
con <- dbConnect(duckdb::duckdb(),dbdir=db_file)
dbExecute(con,"PRAGMA threads=4")
dbWriteTable(con,"wanted",wanted,overwrite=TRUE)

for(k in seq_along(tissues)) {
  tissue <- tissues[k]; qtl_file <- files[k]
  summary_out <- file.path(tissue_dir,paste0(tissue,"_summary.csv"))
  snp_out <- file.path(tissue_dir,paste0(tissue,"_SNP.csv"))
  done_out <- file.path(tissue_dir,paste0(tissue,"_done.txt"))
  if(file.exists(done_out)) {message("Already finished: ",tissue); next}
  message("[",k,"/",length(tissues),"] ",tissue)
  
  # Scan the full tissue file only once; keep only variants found in selected GWAS windows.
  dbExecute(con,"DROP TABLE IF EXISTS qtl_sub")
  sql_path <- gsub("'","''",normalizePath(qtl_file,winslash="/",mustWork=TRUE),fixed=TRUE)
  sql <- sprintf("CREATE TABLE qtl_sub AS SELECT w.locus_id,q.gene_id,q.variant_id,TRY_CAST(q.slope AS DOUBLE) AS slope,TRY_CAST(q.slope_se AS DOUBLE) AS slope_se FROM read_csv_auto('%s',delim='%s',header=true,all_varchar=true) q INNER JOIN wanted w USING (variant_id)",sql_path,"\t")
  dbExecute(con,sql)
  dbExecute(con,"CREATE INDEX qtl_index ON qtl_sub(locus_id,gene_id)")
  matched <- dbGetQuery(con,"SELECT COUNT(*) AS rows,COUNT(DISTINCT variant_id) AS variants FROM qtl_sub")
  message("Matched eQTL rows: ",matched$rows,"; unique variants: ",matched$variants)
  gene_table <- as.data.table(dbGetQuery(con,"SELECT DISTINCT locus_id,gene_id FROM qtl_sub WHERE slope IS NOT NULL AND slope_se>0 ORDER BY locus_id,gene_id"))
  genes_by_locus <- split(gene_table$gene_id,as.character(gene_table$locus_id))
  
  summaries <- list(); snps <- list()
  for(i in seq_along(loci)) {
    x <- loci[[i]]; genes <- genes_by_locus[[as.character(i)]]
    if(!length(genes)) next
    for(gene in genes) {
      eq <- as.data.table(dbGetQuery(con,"SELECT variant_id,slope,slope_se FROM qtl_sub WHERE locus_id=? AND gene_id=? AND slope IS NOT NULL AND slope_se>0",params=list(as.integer(i),gene)))
      for(j in 1:2) {
        d <- merge(x$gwas[[j]],eq,by="variant_id")
        d <- unique(d[is.finite(beta) & is.finite(se) & is.finite(slope) & is.finite(slope_se) & se>0 & slope_se>0],by="variant_id")
        if(nrow(d)<2) next
        tr <- x$traits[j]
        D1 <- list(snp=d$variant_id,position=d$BP,beta=d$beta,varbeta=d$se^2,type=if(tr=="CP") "quant" else "cc")
        D2 <- list(snp=d$variant_id,position=d$BP,beta=d$slope,varbeta=d$slope_se^2,type="quant",sdY=sdY_eQTL)
        if(tr=="CP") D1$sdY <- sdY_CP
        fit <- coloc.abf(D1,D2,p1=p1,p2=p2,p12=p12)
        top <- fit$results[which.max(fit$results$SNP.PP.H4),]
        summaries[[length(summaries)+1L]] <- data.table(Pair=x$pair,GWAS=tr,Tissue=tissue,Gene=gene,Gene_ID=sub("\\..*$","",gene),
                                                        Target_SNP=x$target,CHR=x$chr,BP=x$bp,nsnps=unname(fit$summary["nsnps"]),
                                                        PP.H0=unname(fit$summary["PP.H0.abf"]),PP.H1=unname(fit$summary["PP.H1.abf"]),
                                                        PP.H2=unname(fit$summary["PP.H2.abf"]),PP.H3=unname(fit$summary["PP.H3.abf"]),
                                                        PP.H4=unname(fit$summary["PP.H4.abf"]),candidate_variant=top$snp,
                                                        candidate_snp=d$SNP[match(top$snp,d$variant_id)],candidate_snp_PP=top$SNP.PP.H4)
        if(save_snp_level && unname(fit$summary["PP.H4.abf"])>=snp_level_min_pp) {
          s <- as.data.table(fit$results)
          s[,`:=`(rsID=d$SNP[match(snp,d$variant_id)],Pair=x$pair,GWAS=tr,Tissue=tissue,Gene=gene,Target_SNP=x$target)]
          snps[[length(snps)+1L]] <- s
        }
      }
    }
  }
  if(length(summaries)) fwrite(rbindlist(summaries,fill=TRUE),summary_out)
  if(length(snps)) fwrite(rbindlist(snps,fill=TRUE),snp_out)
  writeLines("complete",done_out)
  message("Finished ",tissue,": ",length(summaries)," tests")
  dbExecute(con,"DROP TABLE qtl_sub")
  rm(gene_table,genes_by_locus,summaries,snps); gc(FALSE)
}

dbDisconnect(con,shutdown=TRUE)
unlink(c(db_file,paste0(db_file,".wal")))

# -------------------- 6. Merge all tissues --------------------
summary_files <- file.path(tissue_dir,paste0(tissues,"_summary.csv"))
summary_files <- summary_files[file.exists(summary_files)]
if(length(summary_files)) {
  results <- rbindlist(lapply(summary_files,fread),fill=TRUE)
  fwrite(results,file.path(out_dir,"coloc_GWAS_eQTL_all.csv"))
  fwrite(results[PP.H4>=0.8],file.path(out_dir,"coloc_GWAS_eQTL_sig.csv"))
  for(pair in selected_pairs) fwrite(results[Pair==pair],file.path(out_dir,paste0("coloc_",pair,"_QTL.csv")))
}
message("Finished GWAS-eQTL coloc across all GTEx v7 tissues.")

