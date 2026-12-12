#!/usr/bin/env Rscript
# LAVA | Local genetic correlations across 21 phenotype pairs
# Werme et al., Nature Genetics 54, 274-282 (2022). doi:10.1038/s41588-022-01017-y
#
# Run from the project directory. Only this R file is needed as analysis code.
#   Rscript LAVA_21pairs.R             # Prepare inputs, run all pairs and summarize
#   Rscript LAVA_21pairs.R prepare     # QC and chromosome splitting only
#   Rscript LAVA_21pairs.R smoke       # After preparation, test MADD and AD at locus 2472
#   Rscript LAVA_21pairs.R run         # Run or resume, then summarize when complete
#   Rscript LAVA_21pairs.R summarize   # Read completed checkpoints and rebuild tables
#   Rscript LAVA_21pairs.R check       # Compare final tables with this study's counts
#
# Dependencies: data.table, R.utils (gzip), LAVA 0.1.5, PLINK 1.9 (preparation only).
# install.packages(c("data.table", "R.utils", "remotes", "matrixsampling", "cpp11"))
# remotes::install_github("josefin-werme/LAVA@f0f641a06e0a264d298ddcd9670e080245f50227")
#
# INPUTS
#   Nine harmonized GWAS tables: SNP CHR BP A1 A2 beta se N MAF (tab-separated).
#   A1 is the effect allele. Use signed effects or log odds ratios. No clumping.
#   AD: original combined GWAS and family-history release. See Section 3 for columns.
#   LD: GRCh37 EUR PLINK prefix (.bed, .bim, .fam), 503 individuals in this study.
#   Loci: GRCh37 partition from the LAVA repository, support_data directory.
#   https://github.com/josefin-werme/LAVA/tree/f0f641a06e0a264d298ddcd9670e080245f50227/support_data
#
# OUTPUTS
#   work/inputs, work/reference, work/results: chromosome files and RDS checkpoints.
#   work/input_QC.tsv and work/overlap_estimates.tsv: input and overlap audit.
#   results/LAVA_local_rg_all_results.csv: one row per completed bivariate test.
#   results/LAVA_21pairs_summary.csv: tested and significant regions by pair.
#   results/locus_status.tsv and univariate_results.tsv: all region states and available tests.
#   results/Bonferroni_significant.csv, FDR_significant.csv and Selected_regions_for_heatmap.csv.
#   results/STATUS.txt: completion and discovery counts.

# 1. User settings --------------------------------------------------------------
# Edit the defaults below or set the corresponding environment variables.
# Use a new work and output directory whenever source files or analysis settings change.
gwas_dir <- Sys.getenv("LAVA_GWAS", "input/gwas")
ad_file  <- Sys.getenv("LAVA_AD", file.path(gwas_dir, "GCST90012877_buildGRCh37.tsv.gz"))
ref      <- Sys.getenv("LAVA_REF", "input/ld/EUR")  # Prefix without file extension
locfile  <- Sys.getenv("LAVA_LOCI", "input/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
plink    <- Sys.getenv("PLINK", "plink")
work     <- Sys.getenv("LAVA_WORK", "work")
out      <- Sys.getenv("LAVA_OUT", "results")
workers  <- as.integer(Sys.getenv("LAVA_WORKERS", "2"))
stage    <- Sys.getenv("LAVA_STAGE", "all")  # Also used when sourcing in RStudio
if (!interactive() && length(commandArgs(TRUE))) stage <- commandArgs(TRUE)[1L]
stopifnot(stage %in% c("all","prepare","smoke","run","summarize","check"), workers >= 1L)

Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

# 2. Trait definitions and sampling correlations --------------------------------
# Internal IDs preserve the original analysis order and seeds. Use abbr for reporting.
# DD = maternal history, MDD = self-reported depression, FD = FTLD-TDP.
# For SRD, cases and controls encode the reported fraction (Quickdraws, Table S5).
# Per-SNP sample sizes come from the GWAS. CP is continuous.
meta <- fread(text="id|abbr|label|source|filename|cases|controls|N
DD|MHD|Maternal history of depression|GCST90476922|DDsummary.txt|31025|284643|315668
MDD|SRD|Self-reported depression|GCST90468123|MDDsummary.txt|0.0649|0.9351|394626
MADD|MADD|Mixed anxiety and depressive disorder|GCST90225526|MADDsummary.txt|3769|498711|502480
AD|AD|Alzheimer's disease or family history of Alzheimer's disease|GCST90012877|GCST90012877_buildGRCh37.tsv.gz|75024|397844|472868
DEM|DEM|Dementia|FinnGen_R12_F5_DEMENTIA|DEMsummary.txt|24864|469981|494845
VD|VD|Vascular dementia|FinnGen_R12_F5_VASCDEM|VDsummary.txt|3624|475484|479108
LBD|LBD|Lewy body dementia|GCST90001390|LBDsummary.txt|2591|4027|6618
FD|FTLD-TDP|Frontotemporal lobar degeneration with TDP-43 pathology|GCST90558311|FDsummary.txt|985|3153|4138
UD|UD|Unspecified dementia|FinnGen_R12_F5_DEMNAS|UDsummary.txt|5388|469981|475369
CP|CP|Cognitive performance|GCST006572|CPsummary.txt|NA|NA|257841", sep="|", na.strings="NA", quote="")
labels <- setNames(meta$abbr, meta$id)
pairs <- CJ(dep=c("DD","MDD","MADD"), target=c("AD","DEM","VD","LBD","FD","UD","CP"))
pairs[, pair := paste(dep, target, sep="_")]
pairs[, trait_pair := paste(labels[dep], labels[target], sep="_")]
stopifnot(nrow(pairs)==21L, match("MADD_AD", pairs$pair)==8L, !anyNA(pairs$trait_pair))

# These are the study's cross-trait LDSC intercepts, estimated upstream with EUR
# LD scores, non-palindromic SNPs and a two-step cutoff of 30. They describe
# sampling error covariance. LAVA estimates the local genetic correlations below.
# For changed GWAS inputs, replace this table with newly estimated intercepts.
# Each row contains two univariate intercepts and one cross-trait intercept.
overlap <- fread(text="pair h2_int1 h2_int2 gcov_int
DD_AD      1.0516158645907583 1.0310949329200847 0.005988945078033303
DD_DEM     1.049086646601112 1.0879577396274407 0.007115641297442354
DD_VD      1.0490951925713097 1.0436066237963564 0.012871009023614792
DD_LBD     1.0515232254132814 1.0031926239512707 0.007999005681480974
DD_FD      1.0514781702295284 1.0133325671209856 0.0022366812113356277
DD_UD      1.0490761606989665 1.0464344998090203 0.004920368828146733
DD_CP      1.051026086299568 1.0239294426642087 -0.004785605888144538
MDD_AD     0.9343931263251357 1.0300985458763856 0.006865264398853007
MDD_DEM    0.9352536071670965 1.089259157973861 -0.0013003420572916423
MDD_VD     0.9353140011749499 1.043609616294831 0.0028291560981187004
MDD_LBD    0.9356303344879626 1.0021528530591841 0.004621897648445202
MDD_FD     0.933610409585406 1.0132071655201842 -0.0034104061336954917
MDD_UD     0.9352810430620491 1.045966723710458 0.004342104872503342
MDD_CP     0.9346239589445741 1.0246886919910354 -0.0016962948748217512
MADD_AD    1.0029588570056105 1.029321742693781 -0.0022949668861796555
MADD_DEM   1.0017290078724959 1.089787532240993 -0.0051909501762528116
MADD_VD    1.0016789469981648 1.0440042494128394 -0.0005790500538299524
MADD_LBD   1.0027487403208166 0.9997059175649073 -0.003405244491643716
MADD_FD    1.0034083586987042 1.0149040036048578 0.008957011080221646
MADD_UD    1.001696355431235 1.0463357809377858 -0.007719581846364513
MADD_CP    1.0029967774863706 1.022193308204061 -0.009528888013793967", sep=" ")
overlap[, sampling_correlation := gcov_int / sqrt(h2_int1 * h2_int2)]
stopifnot(setequal(pairs$pair, overlap$pair), !anyDuplicated(overlap$pair),
          all(overlap$h2_int1 > 0), all(overlap$h2_int2 > 0),
          all(is.finite(overlap$sampling_correlation)), all(abs(overlap$sampling_correlation) < 1))

make_dir <- function(path) {
  dir.create(path, recursive=TRUE, showWarnings=FALSE)
  if (!dir.exists(path)) stop("Cannot create directory: ", path)
}
save_table <- function(x, path) fwrite(x, path, sep="\t", na="NA")
require_files <- function(paths) {
  missing <- paths[!file.exists(paths) | file.size(paths)==0]
  if (length(missing)) stop("Missing or empty input: ", missing[1L])
}
load_loci <- function() {
  require_files(locfile)
  x <- fread(locfile)
  stopifnot(identical(names(x), c("LOC","CHR","START","STOP")), nrow(x)==2495L,
            setequal(x$LOC, 1:2495), setequal(x$CHR, 1:22), all(x$START <= x$STOP))
  x
}

# 3. GWAS quality control and chromosome-specific LD panels ---------------------
# Use the combined AD beta and standard_error with N = 472,868. Only the derived
# chromosome files are written. Each GWAS is matched to the LD reference separately.
prepare_trait <- function(tr, bim) {
  row <- meta[id==tr]
  path <- if (tr=="AD") ad_file else file.path(gwas_dir, row$filename)
  message("Preparing ",row$abbr," from ",basename(path))
  if (tr=="AD") {
    # Clinical-only GWAS_BETA/GWAS_SE are deliberately excluded.
    fields <- c("variant_id","chromosome","base_pair_location","effect_allele","other_allele",
                "beta","standard_error","effect_allele_frequency")
    x <- fread(path,select=fields)
    stopifnot(all(fields %in% names(x)),row$N==472868)
    setnames(x,fields,c("SNP","CHR","BP","A1","A2","beta","se","FRQ"))
    x[,N:=472868L]
    x[,MAF:=pmin(FRQ,1-FRQ)]
  } else {
    fields <- c("SNP","CHR","BP","A1","A2","beta","se","N","MAF")
    x <- fread(path,select=fields)
    stopifnot(all(fields %in% names(x)))
  }
  # Remove invalid variants, all copies of duplicate IDs and SNPs below 1% MAF.
  raw <- nrow(x)
  x <- x[CHR %in% 1:22 & !is.na(SNP) & SNP!="" & A1 %in% c("A","C","G","T") &
         A2 %in% c("A","C","G","T") & A1!=A2 & is.finite(beta) & is.finite(se) &
         se>0 & is.finite(N) & N>2]
  valid <- nrow(x)
  x <- x[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
  unique_rows <- nrow(x)
  x <- x[is.finite(MAF) & MAF>=0.01]
  after_maf <- nrow(x)
  x <- merge(x,bim,by="SNP")
  matched <- nrow(x)
  # The GRCh38 FTLD-TDP source is mapped by unique rsID to GRCh37 reference positions.
  if (tr!="FD") x <- x[CHR==CHR_ref & BP==BP_ref]
  # FinnGen uses endpoint-specific totals. Other per-variant sample sizes are retained.
  if (tr %in% c("DEM","VD","UD")) x[,N:=row$N]
  x[,Z:=beta/se]
  stopifnot(all(is.finite(x$Z)),setequal(x$CHR_ref,1:22))
  for (ch in 1:22) {
    fwrite(x[CHR_ref==ch,.(SNP,A1,A2,N,Z)],file.path(work,"inputs",paste0(tr,"_chr",ch,".tsv")),sep="\t")
  }
  data.table(id=tr,abbr=row$abbr,raw=raw,invalid=raw-valid,duplicate_rows=valid-unique_rows,
             maf_removed=unique_rows-after_maf,LD_matched=matched,kept=nrow(x),N_min=min(x$N),N_max=max(x$N))
}

prepare_inputs <- function() {
  paths <- c(file.path(gwas_dir, meta[id!="AD",filename]), ad_file, paste0(ref, c(".bed",".bim",".fam")))
  require_files(paths)
  if (!nzchar(Sys.which(plink)) && !file.exists(plink)) stop("Set PLINK to the PLINK 1.9 executable.")
  if (dir.exists(file.path(work,"results")) && length(list.files(file.path(work,"results")))) {
    stop("Existing checkpoints found. Use 'run' to resume or select a fresh work directory.")
  }
  make_dir(file.path(work,"inputs"))
  make_dir(file.path(work,"reference"))
  setDTthreads(4L)
  on.exit(setDTthreads(1L))
  bim <- fread(paste0(ref,".bim"), col.names=c("CHR_ref","SNP","CM","BP_ref","R1","R2"))
  bim <- bim[CHR_ref %in% 1:22 & !duplicated(SNP) & !duplicated(SNP,fromLast=TRUE),
             .(SNP,CHR_ref,BP_ref)]
  qc <- rbindlist(lapply(meta$id, prepare_trait, bim=bim))
  save_table(qc, file.path(work,"input_QC.tsv"))
  print(qc)
  rm(bim)
  gc()

  for (ch in 1:22) {
    prefix <- file.path(work,"reference",paste0("EUR_chr",ch))
    log <- paste0(prefix,".console.log")
    args <- c("--bfile", shQuote(ref), "--chr", ch, "--make-bed", "--keep-allele-order",
              "--threads", "2", "--memory", "1500", "--out", shQuote(prefix))
    code <- system2(plink, args, stdout=log, stderr=log)
    if (code!=0L) stop("PLINK failed on chromosome ", ch, ". See ", log)
    require_files(paste0(prefix,c(".bed",".bim",".fam")))
  }
  save_table(overlap, file.path(work,"overlap_estimates.tsv"))
  save_table(meta, file.path(work,"phenotype_metadata.tsv"))
  saveRDS(run_signature(), file.path(work,"prepared.rds"))
}

# Guard against combining checkpoints generated with different settings.
run_signature <- function() {
  files <- c(list.files(file.path(work,"inputs"), pattern="_chr[0-9]+[.]tsv$", full.names=TRUE),
             list.files(file.path(work,"reference"), pattern="[.](bed|bim|fam)$", full.names=TRUE))
  stopifnot(length(files)==10L*22L + 3L*22L)
  require_files(files)
  info <- file.info(files)
  list(loci=unname(tools::md5sum(locfile)), traits=as.data.frame(meta),
       sampling=as.data.frame(overlap), files=basename(files), size=info$size,
       modified=as.numeric(info$mtime), lava=as.character(getNamespaceVersion("LAVA")),
       version=R.version.string, analysis=deparse(body(analyze_task)))
}

# 4. Fit local genetic correlations for one phenotype pair and chromosome --------
# locus_failed = no analyzable locus. univariate_filter = no eligible bivariate test.
# A program error is saved for diagnosis and prevents the final summary.
analyze_task <- function(key, ch, locus_id=NULL) {
  idx <- match(key,pairs$pair)
  stopifnot(!is.na(idx), ch %in% 1:22)
  traits <- strsplit(key,"_",fixed=TRUE)[[1]]
  smoke <- !is.null(locus_id)
  threshold <- 0.05 / nrow(loci_all)  # Each trait must pass this cutoff.
  loci <- loci_all[loci_all$CHR==ch,,drop=FALSE]
  if (smoke) loci <- loci[loci$LOC==as.integer(locus_id),,drop=FALSE]
  stopifnot(nrow(loci)>0L)
  dest <- file.path(work,if (smoke) "smoke" else "results")
  make_dir(dest)
  prefix <- file.path(dest,paste0(key,"_chr",ch,if(smoke) paste0("_loc",locus_id) else ""))

  # Off-diagonal sampling correlation accounts for overlap between the two GWAS.
  r <- overlap$sampling_correlation[match(key,overlap$pair)]
  s <- matrix(c(1,r,r,1),2,dimnames=list(traits,traits))
  matrix_file <- paste0(prefix,".overlap.txt")
  write.table(s,matrix_file,quote=FALSE)
  info <- meta[,.(phenotype=id,cases,controls)]
  info[,filename:=file.path(work,"inputs",paste0(phenotype,"_chr",ch,".tsv"))]
  info_file <- paste0(prefix,".info.tsv")
  fwrite(info,info_file,sep="\t",na="NA",quote=TRUE)

  # LAVA aligns alleles and retains SNPs shared by this pair and the LD panel.
  input <- process.input(info_file,matrix_file,file.path(work,"reference",paste0("EUR_chr",ch)),phenos=traits)

  # Checkpoint every five loci. Revisit only unfinished or failed loci on restart.
  checkpoint <- paste0(prefix,".rds")
  res <- if (!smoke && file.exists(checkpoint)) readRDS(checkpoint) else list()
  for (i in seq_len(nrow(loci))) {
    id <- as.character(loci$LOC[i])
    if (!is.null(res[[id]]) && res[[id]]$status!="error") next
    set.seed(20261207 + idx*10000 + as.integer(id))
    warnings <- character()
    started <- proc.time()[3]
    ans <- tryCatch(withCallingHandlers({
      region <- process.locus(loci[i,],input)
      if (is.null(region)) {
        list(status="locus_failed",univ=NULL,bivar=NULL)
      } else {
        test <- run.univ.bivar(region,univ.thresh=threshold)
        list(status=if (is.null(test$bivar) || !nrow(test$bivar)) "univariate_filter" else "tested",
             univ=test$univ,bivar=test$bivar,n_snps=region$n.snps,K=region$K)
      }
    },warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=function(e) list(status="error",error=conditionMessage(e),univ=NULL,bivar=NULL))
    ans$locus <- loci[i,]
    ans$elapsed_seconds <- unname(proc.time()[3]-started)
    ans$warnings <- warnings
    res[[id]] <- ans
    if (ans$status=="error") message(key," chr",ch," locus ",id,": ",ans$error)
    if (i%%5L==0L || i==nrow(loci)) {
      tmp <- paste0(checkpoint,".tmp")
      saveRDS(res,tmp)
      if (!file.rename(tmp,checkpoint)) stop("Cannot update checkpoint ",checkpoint)
    }
  }
  stopifnot(setequal(names(res),as.character(loci$LOC)),length(res)==nrow(loci))
  if (any(vapply(res,function(x) x$status=="error",logical(1)))) stop("Locus error. Inspect ", checkpoint, " and retry.")
  writeLines(capture.output(sessionInfo()),paste0(prefix,".session.txt"))
  if (smoke) {
    print(res[[1]]$bivar)
  } else {
    writeLines("complete",paste0(prefix,".done"))
  }
  invisible(TRUE)
}

# 5. Schedule all 21 x 22 jobs and resume from completed checkpoints -------------
# PSOCK workers also run on Windows. Each worker reads one chromosome at a time.
run_one <- function(i) {
  key <- tasks$pair[i]
  ch <- tasks$chr[i]
  prefix <- file.path(work,"results",paste0(key,"_chr",ch))
  if (all(file.exists(paste0(prefix,c(".done",".rds"))))) return("")
  tryCatch({
    analyze_task(key,ch)
    ""
  }, error=function(e) paste(key,"chr",ch,conditionMessage(e)))
}

run_all <- function() {
  marker <- file.path(work,"prepared.rds")
  require_files(marker)
  if (!identical(readRDS(marker),run_signature())) {
    stop("The prepared data or analysis settings have changed. Use a fresh work directory.")
  }
  make_dir(file.path(work,"results"))
  save_table(overlap,file.path(work,"overlap_estimates.tsv"))
  writeLines(capture.output(sessionInfo()),file.path(work,"sessionInfo.txt"))
  ids <- seq_len(nrow(tasks))
  if (workers==1L) {
    failures <- vapply(ids,run_one,character(1))
  } else {
    cl <- parallel::makePSOCKcluster(workers, outfile=file.path(work,"workers.log"))
    on.exit(parallel::stopCluster(cl), add=TRUE)
    parallel::clusterCall(cl, function(paths, root) {
      .libPaths(paths)
      setwd(root)
      suppressPackageStartupMessages(library(data.table))
      suppressPackageStartupMessages(library(LAVA))
      setDTthreads(1L)
      NULL
    }, .libPaths(), getwd())
    parallel::clusterExport(cl, c("tasks","pairs","meta","overlap","work","loci_all",
                                  "analyze_task","make_dir","run_one"), envir=environment(run_one))
    failures <- unlist(parallel::parLapplyLB(cl,ids,run_one,chunk.size=1L))
  }
  failures <- failures[nzchar(failures)]
  writeLines(failures,file.path(work,"failed_tasks.txt"))
  if (length(failures)) stop(length(failures)," failed tasks. See failed_tasks.txt and resume with 'run'.")
}

# 6. Validate every region and calculate final P-value adjustments ---------------
# All 462 jobs must be present. Pilot files are excluded by the explicit task list.
summarize_results <- function() {
  loci <- load_loci()
  tasks <- CJ(pair=pairs$pair,chr=1:22)
  paths <- file.path(work,"results",paste0(tasks$pair,"_chr",tasks$chr))
  missing <- !file.exists(paste0(paths,".done")) | !file.exists(paste0(paths,".rds"))
  if (any(missing)) stop(sum(missing)," missing task(s). First: ",paths[which(missing)[1]])
  status <- univ <- bivar <- vector("list",length(paths))
  for (i in seq_along(paths)) {
    key <- tasks$pair[i]
    records <- readRDS(paste0(paths[i],".rds"))
    expected <- loci[CHR==tasks$chr[i]]
    coords <- rbindlist(lapply(records,function(x) as.data.table(x$locus)))
    stopifnot(nrow(coords)==nrow(expected), !anyDuplicated(coords$LOC),
              setequal(coords$LOC,expected$LOC), setequal(names(records),as.character(expected$LOC)),
              identical(as.integer(names(records)),as.integer(coords$LOC)))
    expected <- expected[match(coords$LOC,LOC)]
    for (col in names(expected)) stopifnot(all(coords[[col]]==expected[[col]]))
    coords[,pair:=key]
    states <- vapply(records,function(x) x$status,character(1))
    if (!all(states %in% c("tested","univariate_filter","locus_failed"))) stop("Invalid task: ",paths[i])
    status[[i]] <- copy(coords)
    status[[i]][,status:=unname(states)]
    for (nm in c("elapsed_seconds","n_snps","K")) {
      vals <- vapply(records,function(x) if (is.null(x[[nm]])) NA_real_ else as.numeric(x[[nm]]),numeric(1))
      set(status[[i]],j=nm,value=unname(vals))
    }
    status[[i]][,warnings:=unname(vapply(records,function(x) paste(x$warnings,collapse=" | "),character(1)))]
    # Attach coordinates to each available univariate or bivariate estimate.
    collect <- function(field) {
      tables <- lapply(records,function(x) x[[field]])
      counts <- vapply(tables,function(x) if (is.null(x)) 0L else nrow(x),integer(1))
      if (field=="bivar") stopifnot(all(counts==as.integer(states=="tested")))
      if (!sum(counts)) return(NULL)
      cbind(coords[rep(seq_along(records),counts)],rbindlist(tables,fill=TRUE))
    }
    univ[i] <- list(collect("univ"))
    bivar[i] <- list(collect("bivar"))
  }
  st <- rbindlist(status,fill=TRUE)
  u <- rbindlist(univ,fill=TRUE)
  b <- rbindlist(bivar,fill=TRUE)
  planned <- nrow(loci)*nrow(pairs)
  stopifnot(nrow(st)==planned, !anyDuplicated(st,by=c("pair","LOC")),
            nrow(b)==sum(st$status=="tested"), !anyDuplicated(b,by=c("pair","LOC")))
  if (!nrow(b)) stop("No bivariate estimates. Check the input data and screening results.")
  stopifnot(all(is.finite(b$p)), all(b$p>=0 & b$p<=1), all(is.finite(b$rho)),
            all(b$pair==paste(b$phen1,b$phen2,sep="_")))

  # Primary corrections use all completed tests, pooled across phenotype pairs.
  # The sensitivity analysis uses all planned pair-by-region combinations.
  b[,p_bonferroni_tested:=p.adjust(p,"bonferroni")]
  b[,q_BH:=p.adjust(p,"BH")]
  b[,p_bonferroni_planned:=pmin(1,p*planned)]
  b[,multiplicity_status:="complete"]
  s <- st[,.(loci_processed=.N,loci_tested=sum(status=="tested"),
             loci_screened_out=sum(status=="univariate_filter"),
             loci_not_estimable=sum(status=="locus_failed"),loci_error=sum(status=="error")),by=pair]
  d <- b[,.(significant_bonferroni=sum(p_bonferroni_tested<.05),significant_BH=sum(q_BH<.05),
            minimum_p=min(p)),by=pair]
  s <- merge(s,d,by="pair",all.x=TRUE)
  s[is.na(minimum_p),c("significant_bonferroni","significant_BH"):=list(0L,0L)]
  for (tab in list(st,u,b,s)) {
    set(tab,j="trait_pair",value=pairs$trait_pair[match(tab$pair,pairs$pair)])
    setcolorder(tab,c("trait_pair","pair"))
    setorderv(tab,intersect(c("pair","CHR","START"),names(tab)))
  }
  b[,trait_1:=labels[phen1]]
  b[,trait_2:=labels[phen2]]
  setcolorder(b,c("trait_pair","trait_1","trait_2","pair"))
  u[,trait:=labels[phen]]

  # Select the smallest nominal P per pair for display. Break ties by locus ID.
  # The resulting coefficients are region-specific estimates.
  top <- b[order(pair,p,LOC),.SD[1L],by=pair]
  top[,symbol:=fifelse(p_bonferroni_tested<.05,"**",fifelse(q_BH<.05,"*",""))]

  make_dir(out)
  save_table(st,file.path(out,"locus_status.tsv"))
  save_table(u,file.path(out,"univariate_results.tsv"))
  fwrite(b,file.path(out,"LAVA_local_rg_all_results.csv"))
  fwrite(s,file.path(out,"LAVA_21pairs_summary.csv"))
  fwrite(b[p_bonferroni_tested<.05],file.path(out,"Bonferroni_significant.csv"))
  fwrite(b[q_BH<.05],file.path(out,"FDR_significant.csv"))
  fwrite(top,file.path(out,"Selected_regions_for_heatmap.csv"))
  report <- c(sprintf("Tasks: %d | Pair-region records: %d",length(paths),nrow(st)),
              sprintf("Tested: %d | Screened out: %d | Not estimable: %d | Errors: 0",
                      nrow(b),sum(s$loci_screened_out),sum(s$loci_not_estimable)),
              sprintf("Bonferroni: %d | BH: %d | Planned Bonferroni: %d",
                      sum(b$p_bonferroni_tested<.05),sum(b$q_BH<.05),sum(b$p_bonferroni_planned<.05)))
  writeLines(report,file.path(out,"STATUS.txt"))
  cat(report,sep="\n")
}

# 7. Optional benchmark for the original study data ------------------------------
# These values are checked only after estimation. They do not enter the analysis.
check_study <- function(path=out) {
  x <- fread(file.path(path,"LAVA_local_rg_all_results.csv"))
  s <- fread(file.path(path,"LAVA_21pairs_summary.csv"))
  stopifnot(nrow(x)==316L,uniqueN(x$pair)==21L,!anyDuplicated(x,by=c("pair","LOC")),
            all(x$multiplicity_status=="complete"),all(is.finite(x$p)),all(x$p>=0 & x$p<=1),
            nrow(s)==21L,!anyDuplicated(s$pair),setequal(x$pair,s$pair),
            all(s$loci_processed==2495L),sum(s$loci_tested)==316L,sum(s$loci_error)==0L,
            sum(s$loci_screened_out)==48489L,sum(s$loci_not_estimable)==3590L,
            all(s$loci_tested+s$loci_screened_out+s$loci_not_estimable+s$loci_error==s$loci_processed))
  for (i in seq_len(nrow(s))) {
    y <- x[pair==s$pair[i]]
    stopifnot(nrow(y)==s$loci_tested[i],sum(y$p_bonferroni_tested<.05)==s$significant_bonferroni[i],
              sum(y$q_BH<.05)==s$significant_BH[i],abs(min(y$p)-s$minimum_p[i])<1e-12)
  }
  stopifnot(max(abs(x$q_BH-p.adjust(x$p,"BH")))<1e-12,
            max(abs(x$p_bonferroni_tested-pmin(1,x$p*316)))<1e-12,
            max(abs(x$p_bonferroni_planned-pmin(1,x$p*52395)))<1e-12)
  bh <- x[q_BH<.05]
  bon <- x[p_bonferroni_tested<.05]
  stopifnot(nrow(bh)==23L,uniqueN(bh$LOC)==21L,uniqueN(bh$pair)==12L,nrow(bon)==3L,
            setequal(paste(bon$pair,bon$LOC),c("DD_CP 1589","DD_DEM 2163","MADD_AD 2472")),
            sum(x$p_bonferroni_planned<.05)==1L,x[p_bonferroni_planned<.05,LOC]==2472L)
  cat("Study benchmark passed: 21 pairs, 316 tests, 3 Bonferroni and 23 BH discoveries.\n")
}

# 8. Run the selected stage ------------------------------------------------------
if (stage=="check") {
  check_study()
} else if (stage=="summarize") {
  summarize_results()
} else {
  suppressPackageStartupMessages(library(LAVA))
  if (as.character(getNamespaceVersion("LAVA"))!="0.1.5") {
    warning("The study used LAVA 0.1.5. Results may vary with a different version.")
  }
  invisible(load_loci())
  loci_all <- LAVA::read.loci(locfile)
  tasks <- CJ(pair=pairs$pair, chr=1:22)
  if (stage=="prepare" || (stage=="all" && !file.exists(file.path(work,"prepared.rds")))) {
    prepare_inputs()
  }
  if (stage=="smoke") {
    # Study benchmark: rho = 0.836149, nominal P = 3.31157e-7.
    analyze_task("MADD_AD",22L,2472L)
  }
  if (stage %in% c("all","run")) {
    run_all()
    summarize_results()
  }
}
