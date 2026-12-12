<h1 align="center">Shared genetic signals across multiple dementia and depression phenotypes with concordant neuronal expression changes</h1>

<p align="center">
  <strong>Na Li</strong> (Sichuan University) &nbsp;·&nbsp; <strong>Hexiao Ding</strong> (HK PolyU) &nbsp;·&nbsp; <strong>Jung Sun Yoo</strong> (HK PolyU)
</p>

<p align="center">
  <a href="https://mi2-lab.com/"><strong>MI² Lab</strong> · Molecular Imaging &amp; Intelligence Laboratory</a><br>
  Department of Health Technology and Informatics, The Hong Kong Polytechnic University
</p>

<p align="center">
  <a href="#gwas"><img src="https://img.shields.io/badge/GWAS-10%20phenotypes-305B89?style=flat-square" alt="GWAS · 10 phenotypes"></a>
  <a href="#lava"><img src="https://img.shields.io/badge/LAVA-21%20pairs-137873?style=flat-square" alt="LAVA · 21 pairs"></a>
  <a href="#stage-6"><img src="https://img.shields.io/badge/GTEx%20v7-48%20tissues-5F5694?style=flat-square" alt="GTEx v7 · 48 tissues"></a>
  <a href="#snrna"><img src="https://img.shields.io/badge/snRNA--seq-3%20GEO%20series-8A5335?style=flat-square" alt="snRNA-seq · 3 GEO series"></a>
</p>

<p align="center">
  <a href="#repository">Workflow</a> ·
  <a href="#installation">Setup</a> ·
  <a href="#analysis-guide">Analysis guide</a> ·
  <a href="#data">Data</a> ·
  <a href="#supplementary">Appendices</a> ·
  <a href="#availability">Citation</a> ·
  <a href="#authors-and-contact">Contact</a>
</p>

This repository contains the code for a study of shared genetic signals across dementia and depression phenotypes. We used GWAS summary statistics to identify associated variants, estimate local genetic correlations and prioritise genes. We then examined cell-type-specific expression and gene networks in independent single-nucleus datasets from the human prefrontal cortex.

<a id="repository"></a>

## Workflow

Stage 2 has two parallel analyses. **MTAG** estimates variant associations for each trait and supplies the association profiles used in Stages 3–6. **LAVA** estimates local genetic correlations directly from the original GWAS summary statistics. You can run either analysis independently.

| Guide | Code | Main output |
| :---: | :--- | :--- |
| [01](#stage-1) | [GWAS quality control](Step%201.%20Quality%20control_GWAS/) | Harmonised summary statistics |
| [02A](#mtag) | [MTAG](Step%202.%20MTAG_Linux%20command/Step2-MTAG_linux.txt) | Trait-specific associations for each phenotype pair |
| [02B](#lava) | [**LAVA**](Step%202.%20MTAG_Linux%20command/LAVA%20analyses.R) | Local genetic correlations across 21 phenotype pairs |
| [03](#stage-3) | [FUMA annotation](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/) | Annotated loci and checks against the original GWAS |
| [04](#stage-4) | [Catalogue review and SMR](Step%204.%20Novel%20loci%20definition%20and%20replication/) | Previously reported associations and SMR estimates |
| [05](#stage-5) | [Trait–trait colocalisation](Step%205.%20Trait-trait%20colocalisation%20analysis/) | Evidence for shared causal variants between traits |
| [06](#stage-6) | [GWAS–eQTL colocalisation](Step%206.%20trait-eQTL%20colocalisation%20analysis/) | Gene–tissue associations across 48 GTEx v7 tissues |
| [07](#stage-7) | [Brain snRNA-seq](Step%207.%20Single-cell%20RNA%20analysis/) | Differential expression, co-expression, cell communication and virtual perturbation |

<details>
<summary><strong>View the analysis workflow</strong></summary>

```mermaid
flowchart TD
    Q["01 · GWAS quality control"] --> M["02A · MTAG"]
    Q --> L["02B · LAVA"]
    L --> R["Local genetic correlations"]
    M --> F["03 · FUMA annotation"]
    F --> S["04 · Catalogue review and SMR"]
    F --> C["05 · Trait–trait colocalisation"]
    C --> E["06 · GWAS–eQTL colocalisation"]
    E -.->|Candidate genes| A["07 · Cell-type analyses"]
    N["Prefrontal cortex snRNA-seq"] --> A
    classDef genetics fill:#eaf1fa,stroke:#54789f,color:#183653
    classDef local fill:#e2f4ef,stroke:#338377,color:#124a42
    classDef tissue fill:#f0ebfa,stroke:#8874aa,color:#483668
    class Q,M,F,S,C genetics
    class L,R local
    class E,N,A tissue
```

The dotted arrow indicates gene selection for follow-up in the independent brain cohorts. The single-nucleus scripts read expression matrices and donor metadata.

</details>

<a id="installation"></a>

## Setup

Clone the code from a Bash shell. The [supplementary PDFs](#supplementary) can be retrieved separately with Git LFS.

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis.git
cd Dementia_Depression_Multi-traits-analysis
```

<a id="requirements"></a>

### Software requirements

Install the tools for the stages you plan to run. The [LAVA instructions](#lava) include the exact R package revision, input paths and test command.

| Analysis | Software |
| :--- | :--- |
| GWAS preparation and colocalisation | R, Bioconductor, `coloc` and `duckdb` |
| MTAG | Linux or WSL with a separate Python 2.7 environment as described in [Step2-MTAG_linux.txt](Step%202.%20MTAG_Linux%20command/Step2-MTAG_linux.txt) |
| LAVA | R with `LAVA` 0.1.5, `data.table` and `R.utils`, plus [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) for preparation |
| Annotation and catalogue review | [FUMA](https://fuma.ctglab.nl/) and Python 3 with `pandas` and `numpy` |
| SMR | [SMR executable](https://yanglab.westlake.edu.cn/software/smr/) for your platform |
| Single-nucleus analyses | R with Seurat v5 and the packages listed below |

<details>
<summary><strong>R packages and installation commands</strong></summary>

| Analysis | Main packages |
| :--- | :--- |
| GWAS QC | `data.table`, `dplyr`, `httr`, `MungeSumstats`, `rtracklayer`, `GenomicRanges`, `IRanges` |
| Genome references | `SNPlocs.Hsapiens.dbSNP144.GRCh37`, `SNPlocs.Hsapiens.dbSNP144.GRCh38`, `BSgenome.Hsapiens.1000genomes.hs37d5`, `BSgenome.Hsapiens.NCBI.GRCh38` |
| Local genetic correlation | `LAVA`, `data.table`, `R.utils`. See [Stage 2B](#lava) for installation. |
| Colocalisation | `coloc`, `DBI`, `duckdb` |
| Single-nucleus processing | `Seurat`, `Matrix`, `GEOquery`, `harmony`, `SingleCellExperiment`, `scater` |
| Differential expression | `MAST`, `muscat`, `edgeR`, `limma` |
| Network analysis | `hdWGCNA`, `WGCNA`, `CellChat`, `scTenifoldKnk`, `igraph`, `future` |
| Tables and visualisation | `tidyverse`, `openxlsx`, `writexl`, `readxl`, `ggrepel`, `patchwork`, `cowplot`, `ComplexHeatmap`, `viridis`, `qs` |

Install the core GWAS preparation and colocalisation packages in R.

```r
install.packages(c(
  "BiocManager", "data.table", "dplyr", "httr", "coloc", "DBI", "duckdb"
))

BiocManager::install(c(
  "MungeSumstats", "rtracklayer", "GenomicRanges", "IRanges",
  "SNPlocs.Hsapiens.dbSNP144.GRCh37",
  "SNPlocs.Hsapiens.dbSNP144.GRCh38",
  "BSgenome.Hsapiens.1000genomes.hs37d5",
  "BSgenome.Hsapiens.NCBI.GRCh38"
))
```

For Stage 7, add the single-nucleus packages listed above. Use the maintained installation instructions for [hdWGCNA](https://smorabit.github.io/hdWGCNA/), [CellChat](https://github.com/jinworks/CellChat) and [scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk), together with the libraries loaded in [`Step7-scRNA_analysis_Rset.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-scRNA_analysis_Rset.R).

</details>

<details>
<summary><strong>Python environments for MTAG and FUMA post-processing</strong></summary>

Follow the [MTAG installation instructions](https://github.com/JonJala/mtag) and [study commands](Step%202.%20MTAG_Linux%20command/Step2-MTAG_linux.txt) for the Python 2.7 environment with `numpy`, `scipy`, `pandas`, `argparse`, `bitarray` and `joblib`.

Create a separate environment for FUMA post-processing and catalogue searches.

```bash
conda create -n dementia_depression_py python=3.10 pandas numpy -y
conda activate dementia_depression_py
```

</details>

<details>
<summary><strong>Local paths, phenotype selection and computing resources</strong></summary>

Several scripts contain local Windows paths or Linux/WSL examples. Set paths and create output directories for your platform before running each module. Adjust the CellChat parallel plan for your operating system.

- **GWAS inputs.** Set source column mappings, genome builds and sample-size fields.
- **Trait pairs.** Align MTAG input order, FUMA job mappings, Stage 5 `analysis_list` and Stage 6 `selected_pairs`.
- **LAVA.** Configure the original GWAS inputs, the LD reference and the locus file as described in [Stage 2B](#lava).
- **Transcriptomic inputs.** Set the object name, cohort, diagnosis labels, donor identifiers, sex coding and output directory.
- **Follow-up analyses.** Set eQTL and reference paths, network parameters and `target_gene` for virtual perturbation.

GTEx v7 processing requires disk space for the archive, extracted tissue files and a temporary database. The virtual perturbation script converts selected counts to a dense matrix, so memory use depends on the number of genes and nuclei retained.

</details>

<a id="analysis-guide"></a>

## Analysis guide

<a id="stage-1"></a>

### 01 · Prepare GWAS summary statistics

Run the relevant blocks in [`Step1-QC_GWAS_DEMtraits.R`](Step%201.%20Quality%20control_GWAS/Step1-QC_GWAS_DEMtraits.R), [`Step1-QC_GWAS_DDtraits.R`](Step%201.%20Quality%20control_GWAS/Step1-QC_GWAS_DDtraits.R) and [`Step1-QC_GWAS_Finngen.R`](Step%201.%20Quality%20control_GWAS/Step1-QC_GWAS_Finngen.R) after adapting their source-field mappings.

The scripts standardise variant identifiers and association fields, derive effects or uncertainty where needed, calculate frequency/Z-statistic fields, and call `MungeSumstats::format_sumstats()`. Specified GRCh38 sources are converted to GRCh37 with `rtracklayer::liftOver()`.

Use the full harmonised tables for the nine non-AD inputs to [LAVA](#lava). The LAVA script reads the original combined AD release directly. For MTAG and LDSC, use the corresponding formatted files.

<a id="stage-2"></a>
<a id="mtag"></a>

### 02A · Estimate trait-specific associations with MTAG

[Step2-MTAG_linux.txt](Step%202.%20MTAG_Linux%20command/Step2-MTAG_linux.txt) documents the environment and command sequence. MTAG produces one association table per trait in each joint analysis. Preserve the input order when assigning the two output tables to phenotypes.

<details>
<summary><strong>Example command for self-reported depression and Alzheimer’s disease</strong></summary>

Activate the Python 2.7 environment and run this command from the directory containing `mtag.py`. The filename code `MDD` denotes self-reported depression in the GWAS files.

```bash
python mtag.py \
  --sumstats "/path/to/MTAGMDDsummary.txt,/path/to/MTAGADsummary.txt" \
  --out "/path/to/MTAG_results/MDD_AD/mtag_results" \
  --n_min 0.0 \
  --force \
  --stream_stdout
```

The option `--n_min 0.0` disables the sample-size-ratio filter. The `--force` flag permits estimation when an input trait’s mean chi-square is below 1.02. Inspect the diagnostic log for those runs.

</details>

Each output directory contains `mtag_results_trait_1.txt`, `mtag_results_trait_2.txt` and the run log.

<a id="lava"></a>

### 02B · Estimate local genetic correlations with LAVA

[**LAVA analyses.R**](Step%202.%20MTAG_Linux%20command/LAVA%20analyses.R) estimates the genetic correlation (*r*<sub>g</sub>) between two phenotypes within a genomic region. It pairs each of three depression phenotypes with six dementia phenotypes and cognitive performance, giving **21 pairs**. The analysis uses unclumped, single-trait GWAS summary statistics and runs independently of MTAG and FUMA.

| Depression phenotypes | Dementia and cognition phenotypes | Genomic coverage |
| :--- | :--- | :--- |
| MHD, SRD, MADD | AD, DEM, VD, LBD, FTLD-TDP, UD, CP | 2,495 GRCh37 regions on chromosomes 1–22 |

The output column `trait_pair` uses the [reporting labels](#gwas). The `pair` column preserves the original file codes. For example, `MHD_CP` and `DD_CP` identify the same comparison.

**Run from the repository root** after configuring the inputs below. Use the optional `smoke` step to test one region before starting the full run.

```bash
Rscript "Step 2. MTAG_Linux command/LAVA analyses.R" prepare
Rscript "Step 2. MTAG_Linux command/LAVA analyses.R" smoke
Rscript "Step 2. MTAG_Linux command/LAVA analyses.R" run
```

Start with `results/LAVA_21pairs_summary.csv` for counts by phenotype pair. Open `results/LAVA_local_rg_all_results.csv` for each region’s correlation estimate (`rho`), nominal *P* value and multiple-testing corrections.

<details>
<summary><strong>Installation, input files and path settings</strong></summary>

Install the study version of [LAVA 0.1.5](https://github.com/josefin-werme/LAVA/tree/f0f641a06e0a264d298ddcd9670e080245f50227) in R. The preparation step also requires [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/).

```r
install.packages(c("data.table", "R.utils", "remotes", "matrixsampling", "cpp11"))
remotes::install_github("josefin-werme/LAVA@f0f641a06e0a264d298ddcd9670e080245f50227")
```

The script resolves relative paths from the working directory. Set the environment variables below or edit the defaults in Section 1 of the script.

| Setting | Default | Content |
| :--- | :--- | :--- |
| `LAVA_GWAS` | `input/gwas` | Nine harmonised GWAS tables named `<code>summary.txt` |
| `LAVA_AD` | `GCST90012877_buildGRCh37.tsv.gz` in `LAVA_GWAS` | Original combined AD GWAS and family-history release |
| `LAVA_REF` | `input/ld/EUR` | GRCh37 European LD reference prefix for the `.bed`, `.bim` and `.fam` files. The study used 503 individuals. |
| `LAVA_LOCI` | [GRCh37 locus file](https://raw.githubusercontent.com/josefin-werme/LAVA/f0f641a06e0a264d298ddcd9670e080245f50227/support_data/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile) in `input/` | Locus definitions with `LOC`, `CHR`, `START` and `STOP` columns |
| `PLINK` | `plink` | PLINK 1.9 executable on the search path or its full path |
| `LAVA_WORK` | `work` | Prepared inputs, split LD panels, logs and checkpoints |
| `LAVA_OUT` | `results` | Final tables and completion report |
| `LAVA_WORKERS` | `2` | Number of parallel R workers |

**Locus file.** Save the downloaded partition as `input/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile` or point `LAVA_LOCI` to its full path.

**Nine harmonised tables.** Use the filename codes `DD`, `MDD`, `MADD`, `DEM`, `VD`, `LBD`, `FD`, `UD` and `CP`. For example, the maternal history file is `DDsummary.txt`. Each tab-separated file must contain `SNP`, `CHR`, `BP`, `A1`, `A2`, `beta`, `se`, `N` and `MAF`. Use signed effects or log odds ratios with `A1` as the effect allele.

**AD input.** The script reads `beta` and `standard_error` from the combined [GCST90012877](https://www.ebi.ac.uk/gwas/studies/GCST90012877) release and sets *N* = 472,868. The Stage 1 AD code reads the clinical-only fields `GWAS_BETA` and `GWAS_SE`. Keep the original compressed release as the LAVA input.

**Sample overlap.** Section 2 contains the study’s univariate and cross-trait LD score regression (LDSC) intercepts. Their ratio, `gcov_int / sqrt(h2_int1 * h2_int2)`, supplies the sampling correlation for each pair. If the GWAS inputs change, re-estimate the intercepts and update the metadata. Use fresh work and output directories whenever inputs or analysis settings change.

</details>

<details>
<summary><strong>Variant QC, local heritability screening and multiple testing</strong></summary>

1. **Prepare variants.** The script removes invalid records and all copies of duplicated SNP IDs, retains variants with MAF ≥ 0.01 and computes `Z = beta / se`. It matches each GWAS to the LD reference by SNP ID and position. For FTLD-TDP, unique rsIDs map the GRCh38 source to GRCh37 reference positions.
2. **Screen each region.** LAVA aligns alleles and retains SNPs shared by the two traits and the LD panel. Both traits must pass the local heritability test at *P* < 0.05 / 2,495 before LAVA tests their local genetic correlation.
3. **Adjust across pairs.** The script pools all completed bivariate tests across the 21 pairs. It reports Bonferroni-adjusted *P* values (`p_bonferroni_tested`) and Benjamini–Hochberg *q* values (`q_BH`), each at a threshold of 0.05. A sensitivity analysis uses all 21 × 2,495 = **52,395 planned pair–region combinations** for Bonferroni correction (`p_bonferroni_planned`).

A local genetic correlation describes the direction and strength of shared genetic effects within a region. [Stage 5](#stage-5) addresses a separate question by testing whether two association profiles support a shared causal variant.

</details>

<details>
<summary><strong>Checkpoints, output files and study benchmarks</strong></summary>

The `smoke` command tests MADD and AD at locus 2472 on chromosome 22. Its output is stored separately in `work/smoke/`. The full run schedules 462 tasks (21 pairs × 22 chromosomes) and saves checkpoints every five loci and at the end of each task.

| Command argument | When to use it |
| :--- | :--- |
| `all` (default) | Prepare inputs if needed, run the analyses and summarise the results |
| `prepare` | Run input QC and split GWAS and LD files by chromosome |
| `smoke` | Test one region after preparation |
| `run` | Start or resume prepared analyses and summarise all completed tasks |
| `summarize` | Rebuild the tables from all 462 completed tasks |
| `check` | Compare the final tables with the benchmarks for the original study inputs |

After an interruption, use `run` to resume. Inspect `work/failed_tasks.txt` if a task fails. When sourcing the script in RStudio, set `LAVA_STAGE` to the desired argument.

| File under the default output directories | Contents |
| :--- | :--- |
| `work/input_QC.tsv` and `work/overlap_estimates.tsv` | Variant counts and pair-specific LDSC estimates |
| `results/locus_status.tsv` | All planned combinations, including `tested`, `univariate_filter` and `locus_failed` |
| `results/univariate_results.tsv` | Available local heritability tests |
| `results/LAVA_local_rg_all_results.csv` | One row per completed bivariate test, including `rho`, `p` and adjusted statistics |
| `results/LAVA_21pairs_summary.csv` | Numbers of processed, tested and significant regions per pair |
| `results/Bonferroni_significant.csv` and `results/FDR_significant.csv` | Tests passing each primary correction |
| `results/Selected_regions_for_heatmap.csv` | Region with the smallest nominal *P* for each tested pair, with ties resolved by locus ID |
| `results/STATUS.txt` | Completion and significance counts |

**Original study benchmarks.** The optional `check` command expects 316 completed bivariate tests, 48,489 combinations excluded by the univariate screen and 3,590 without an estimable locus. Of the 316 tests, 3 pass Bonferroni correction and 23 pass the Benjamini–Hochberg threshold. One passes Bonferroni correction across all 52,395 planned combinations. These counts are checked after estimation and apply only to the original inputs.

The heatmap file contains region-specific correlations. Different phenotype pairs can select different regions.

</details>

<a id="stage-3"></a>

### 03 · Process FUMA annotation outputs

Submit the MTAG association files to [FUMA](https://fuma.ctglab.nl/) and download the output for each job. The scripts merge SNP and locus annotations by target trait, check associations against the original GWAS and add the partner trait’s MTAG statistics.

The original-GWAS filter uses `P ≤ 0.01` and effect-direction agreement after accounting for matched or swapped alleles. Partner-trait inspection records whether an included MTAG association reaches `P < 5 × 10⁻⁸`.

<details>
<summary><strong>FUMA commands, script order and required files</strong></summary>

Configure local paths and run the first script from the repository root.

```bash
conda activate dementia_depression_py
python "Step 3. Functional mapping and annotation (FUMA)/Step3-FUMA_1_Table_creating.py"
```

Run the remaining scripts in the order shown. Complete the additional FUMA jobs expected under `4_FUMA_for_ld/` before running the independent-SNP step.

| Script | Function |
| :--- | :--- |
| [`Step3-FUMA_1_Table_creating.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_1_Table_creating.py) | Assemble annotation tables and label lead SNPs `Top` |
| [`Step3-FUMA_2_Merging_by_trait.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_2_Merging_by_trait.py) | Combine pair-specific tables by target trait |
| [`Step3-FUMA_3_Robust_filter.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_3_Robust_filter.py) | Export failed original-GWAS checks and reasons |
| [`Step3-FUMA_4_Delete_failed.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_4_Delete_failed.py) | Remove matching failed SNP–trait rows |
| [`Step3-FUMA_5_Unique_IndSNPs.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_5_Unique_IndSNPs.py) | Parse independent SNPs defined in the additional FUMA jobs |
| [`Step3-FUMA_6.1_ExamSNPs_dementia.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_6.1_ExamSNPs_dementia.py) | Add depression-related partner statistics |
| [`Step3-FUMA_6.2_ExamSNPs_depression.py`](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/Step3-FUMA_6.2_ExamSNPs_depression.py) | Add dementia/cognition partner statistics |

FUMA inputs include `leadSNPs.txt`, `IndSigSNPs.txt`, `snps.txt`, `annov.txt`, `GenomicRiskLoci.txt` and `genes.txt`. Retain the files and job settings together.

</details>

<a id="stage-4"></a>

### 04 · Review catalogue evidence and run SMR

[`Step4-NovelLoci_definition.py`](Step%204.%20Novel%20loci%20definition%20and%20replication/Step4-NovelLoci_definition.py) searches phenotype terms in FUMA's `gwascatalog.txt` and returns matching genomic-locus identifiers. These matches support manual review of previously reported associations and locus boundaries.

[`Step4-NovelLoci_replication_SMR.txt`](Step%204.%20Novel%20loci%20definition%20and%20replication/Step4-NovelLoci_replication_SMR.txt) contains commands for SMR follow-up using brain expression-summary data, GWAS statistics, a gene list and a PLINK-format 1000 Genomes EUR reference. The example includes a 1,000 kb cis window.

<a id="stage-5"></a>

### 05 · Evaluate trait–trait colocalisation

[`Step5-Coloc_Trait-Trait.R`](Step%205.%20Trait-trait%20colocalisation%20analysis/Step5-Coloc_Trait-Trait.R) applies `coloc::coloc.abf()` to paired regional MTAG profiles. It selects FUMA `Top` SNPs as sentinels and extracts ±200 kb windows. Regional screening requires a minimum original-GWAS P value of `5 × 10⁻⁴` or lower in at least one trait. All matched variants within retained windows enter the colocalisation analysis.

The model uses `p1 = p2 = 1 × 10⁻⁴` and `p12 = 5 × 10⁻⁶`. Cognitive performance is quantitative with `sdY = 1`. The other GWAS inputs are configured as case–control. The implementation requires at least two matched variants.

The script writes regional H0–H4 probabilities to `coloc_<PAIR>.csv` and conditional variant-level probabilities to `coloc_<PAIR>_SNP.csv`.

[`Step5-Coloc_Trait-Trait_sensitivity.R`](Step%205.%20Trait-trait%20colocalisation%20analysis/Step5-Coloc_Trait-Trait_sensitivity.R) generates prior-sensitivity plots for selected tests using the decision rule `H4 > 0.7`. The analysis assumes at most one causal variant per trait in each region. `SNP.PP.H4` describes variant probabilities conditional on a shared causal signal.

<a id="stage-6"></a>

### 06 · Evaluate GWAS–eQTL colocalisation

[`Step6-Coloc_GWAS-eQTL.R`](Step%206.%20trait-eQTL%20colocalisation%20analysis/Step6-Coloc_GWAS-eQTL.R) analyses **all 48 GTEx v7 tissues** using the all-associations resource. Candidate variants from Stage 5 regions with `PP.H4 ≥ 0.7` define new ±200 kb windows. Each trait-specific MTAG profile is tested separately against each gene–tissue eQTL profile using the same priors as Stage 5. Expression is configured as quantitative with `sdY = 1`.

GRCh37 position/allele keys connect GWAS variants to GTEx identifiers. Matching allows allele-order swaps and single-nucleotide strand complements. The script excludes ambiguous mappings. DuckDB queries the large tissue files. The eQTL input retains regional associations irrespective of individual-SNP significance.

| Output | Selection |
| :--- | :--- |
| Per-tissue tables and `coloc_GWAS_eQTL_all.csv` | All completed gene–tissue tests |
| `coloc_GWAS_eQTL_sig.csv` | `PP.H4 ≥ 0.8` |
| Stored SNP-level records | `PP.H4 ≥ 0.7` when SNP-level output is enabled |

[`Step6-Coloc_GWAS-eQTL_sensitivity.R`](Step%206.%20trait-eQTL%20colocalisation%20analysis/Step6-Coloc_GWAS-eQTL_sensitivity.R) examines brain-tissue tests with `PP.H4 > 0.7`. Gene identifiers remain Ensembl IDs. Completion markers allow tissue-level resumption. Use a fresh output directory after changing the configuration.

<a id="stage-7"></a>

### 07 · Analyse brain single-nucleus transcriptomes

[`Step7-01scRNA_analysis_qc.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-01scRNA_analysis_qc.R) prepares the dementia, AD-subgroup and MDD analysis objects. Published cell-type annotations are retained. Depression preprocessing includes log-normalisation, 3,000 variable genes and Harmony integration by donor sample. Downstream scripts use the dementia cohort as an example, with alternative inputs and settings for the AD subgroup and MDD cohort.

The major populations are astrocytes, endothelial cells, excitatory neurons, inhibitory neurons, microglia, oligodendrocytes and oligodendrocyte precursor cells. Ependymal or mixed/unknown annotations are excluded as specified in each module.

| Analysis | Data and method | Main output |
| :--- | :--- | :--- |
| Differential expression | MAST on log-normalised RNA within cell type, adjusting for `sex` and `nFeature_RNA` | Gene tables by cell type |
| Pseudobulk | muscat/edgeR on counts summed by donor and cell type, with `~ 0 + group_id + sex` | Donor-level case–control contrasts |
| Co-expression | hdWGCNA signed networks from metacells within donor and cell type | Modules, eigengenes, connectivity and hub genes |
| Module comparisons | Wilcoxon tests on cellular eigengenes and preservation against control networks with 250 permutations | Module comparison and preservation tables |
| Communication | CellChat on log-normalised RNA pooled by condition with `CellChatDB.human` | Ligand–receptor and pathway networks |
| Virtual perturbation | scTenifoldKnk on neuronal counts by cell type and diagnosis | Differential regulation after virtual knockout |

The scripts use cohort objects with RNA counts, normalised expression, cell-type labels and donor metadata. They export processed Seurat objects, tables, network objects and figures.

<details>
<summary><strong>Single-nucleus script index and analysis settings</strong></summary>

| Script | Function |
| :--- | :--- |
| [`Step7-scRNA_analysis_Rset.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-scRNA_analysis_Rset.R) | Load packages and configure the working directory |
| [`Step7-01scRNA_analysis_qc.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-01scRNA_analysis_qc.R) | Import data, join metadata and prepare cohort objects |
| [`Step7-02scRNA_analysis_DGE.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-02scRNA_analysis_DGE.R) | Run both MAST and pseudobulk analyses |
| [`Step7-03scRNA_analysis_hdWGCNA.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-03scRNA_analysis_hdWGCNA.R) | Construct and compare co-expression modules |
| [`Step7-04scRNA_analysis_CellChat.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-04scRNA_analysis_CellChat.R) | Infer and compare communication networks |
| [`Step7-05scRNA_analysis_scTenifoldKnk.R`](Step%207.%20Single-cell%20RNA%20analysis/Step7-05scRNA_analysis_scTenifoldKnk.R) | Perform virtual network perturbation |

**Preprocessing.** Dementia nuclei are retained with `nFeature_RNA < 9000` and `nCount_RNA < 60000`. The depression cohort uses the following sample-specific thresholds.

| Category | UMI count | Detected genes | Mitochondrial fraction |
| :--- | :--- | :--- | :--- |
| Female v2 | `< 25,000` | `> 250` | `< 10%` |
| Female v3 | `< 120,000` | `> 350` | `< 10%` |
| Male | `< 35,000` | `> 350` | `< 10%` |

Both workflows use RNA log-normalisation with a scale factor of 10,000. Depression neighbour construction and UMAP use the first 20 Harmony dimensions, with `k.param = 30` and clustering resolution 0.7.

**Differential expression.** MAST uses `min.pct = 0.1`, `logfc.threshold = 0` and exports all tested genes. Up/Down labels use the returned `p_val_adj < 0.05` and absolute log2 fold change ≥0.25. Pseudobulk retains genes detected in more than ten cells before aggregation and runs `pbDS(method = "edgeR", min_cells = 10, filter = "both")`. Preserve each method's adjusted-P columns.

**Co-expression.** Gene selection requires expression in at least 1% of cells. Metacell settings are `k = 25`, `max_shared = 10` and `min_cells = 50`. Soft-thresholding powers are set separately for each cohort and cell type. The script exports module assignments and the top 20 hub genes per module.

**Communication.** CellChat uses `type = "triMean"`, `population.size = FALSE`, 100 bootstraps and a minimum group size of ten cells. The pathway-ranking comparison uses `do.stat = FALSE`.

**Virtual perturbation.** The supplied example selects excitatory and inhibitory neurons. It uses 10,000 variable genes, includes the target when present, skips groups with fewer than 500 cells and subsamples groups exceeding 10,000 cells. Network settings include `nc_nNet = 10`, `nc_nCells = 500` and seed 123.

</details>

<a id="data"></a>

## Data sources

<a id="gwas"></a>

### GWAS summary statistics

The study includes **three depression phenotypes**, **six dementia phenotypes** and **cognitive performance**. The codes below match the script inputs and filenames.

| Code | Phenotype | Total *N* | Cases / controls | Source and study |
| :--- | :--- | ---: | :--- | :--- |
| `DD` | Maternal history of depression (MHD) | 315,668 | 31,025 / 284,643 | [GCST90476922](https://www.ebi.ac.uk/gwas/studies/GCST90476922)<br>[Verma et al., 2024](https://doi.org/10.1126/science.adj1182) |
| `MDD` | Self-reported depression (SRD) | 394,626 | Not separately reported | [GCST90468123](https://www.ebi.ac.uk/gwas/studies/GCST90468123)<br>[Loya et al., 2025](https://doi.org/10.1038/s41588-024-02044-7) |
| `MADD` | Mixed anxiety and depressive disorder, ICD-10 F41.2 | 502,480 | 3,769 / 498,711 | [GCST90225526](https://www.ebi.ac.uk/gwas/studies/GCST90225526)<br>[Brasher et al., 2023](https://doi.org/10.1111/gbb.12851) |
| `DEM` | Dementia | 494,845 | 24,864 / 469,981 | [FinnGen F5_DEMENTIA](https://r12.risteys.finngen.fi/endpoints/F5_DEMENTIA)<br>[Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8) |
| `AD` | Alzheimer's disease or family history of Alzheimer's disease | 472,868 | Composite sample | [GCST90012877](https://www.ebi.ac.uk/gwas/studies/GCST90012877)<br>[Schwartzentruber et al., 2021](https://doi.org/10.1038/s41588-020-00776-w) |
| `VD` | Vascular dementia | 479,108 | 3,624 / 475,484 | [FinnGen F5_VASCDEM](https://r12.risteys.finngen.fi/endpoints/F5_VASCDEM)<br>[Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8) |
| `LBD` | Lewy body dementia, discovery WGS | 6,618 | 2,591 / 4,027 | [GCST90001390](https://www.ebi.ac.uk/gwas/studies/GCST90001390)<br>[Chia et al., 2021](https://doi.org/10.1038/s41588-021-00785-3) |
| `FD` | Frontotemporal lobar degeneration with TDP-43 pathology (FTLD-TDP) | 4,138 | 985 / 3,153 | [GCST90558311](https://www.ebi.ac.uk/gwas/studies/GCST90558311)<br>[Pottier et al., 2025](https://doi.org/10.1038/s41467-025-59216-0) |
| `UD` | Unspecified dementia | 475,369 | 5,388 / 469,981 | [FinnGen F5_DEMNAS](https://r12.risteys.finngen.fi/endpoints/F5_DEMNAS)<br>[Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8) |
| `CP` | Cognitive performance | 257,841 | Quantitative phenotype | [GCST006572](https://www.ebi.ac.uk/gwas/studies/GCST006572)<br>[Lee et al., 2018](https://doi.org/10.1038/s41588-018-0147-3) |

All GWAS datasets are of European ancestry. The FinnGen endpoints represent Finnish participants. The SRD and MADD datasets are from UK Biobank. The FinnGen filenames in Stage 1 identify release R12.

**Identifier convention.** The GWAS filename code `MDD` refers to **self-reported depression**. In Stage 7, `MDD` denotes the **major depressive disorder transcriptomic cohort**. Some FUMA filenames additionally use `MD` for MADD and `D` for DEM.

**Sample definitions.** The AD dataset combines clinical case–control and family-history samples. Vascular and unspecified dementia are included within the broader FinnGen dementia endpoint. The FTLD-TDP count follows the publication and catalogue. Deposited summary-statistic metadata reports a total of 4,128.

<a id="snrna"></a>

### Single-nucleus RNA sequencing

| Accession | Cohort and tissue | Cases / controls | Study |
| :--- | :--- | :--- | :--- |
| [GSE213982](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213982) | Female MDD cohort, dorsolateral prefrontal cortex, BA9 | 20 / 18 | [Maitra et al., 2023](https://pubmed.ncbi.nlm.nih.gov/37217515/) |
| [GSE144136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144136) | Male MDD cohort, dorsolateral prefrontal cortex, BA9 | 17 / 16 | [Nagy et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32341540/)<br>[Lutz et al., 2021](https://pubmed.ncbi.nlm.nih.gov/33602921/) |
| [GSE303823](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303823) | Dementia cohort, prefrontal cortex | 16 / 4 | [Chia et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40826098/) |

The combined MDD cohort comprises **37 cases and 34 controls** after the documented male-sample exclusions, `M25` and `M24_2`. The dementia cohort comprises six donors with dementia with Lewy bodies, six with Parkinson's disease dementia and four with Alzheimer's disease, compared with four cognitively unimpaired controls. The AD subgroup uses the four AD donors and the same four controls.

The dementia input is the annotated object `GSE303823_rna_annotated.rds`. Depression counts are read from the combined matrix distributed under GSE213982, with sample metadata obtained from both depression GEO series.

<details>
<summary><strong>Processed dataset sizes</strong></summary>

The following nucleus counts are reported after preprocessing. They include ependymal or mixed annotations before their exclusion from the relevant downstream analyses.

| Analysis object | Case nuclei | Control nuclei | Total nuclei |
| :--- | ---: | ---: | ---: |
| Dementia, all included subtypes | 65,143 | 22,127 | 87,270 |
| AD subgroup | 33,466 | 22,127 | 55,593 |
| Major depressive disorder | 93,273 | 66,766 | 160,039 |

The AD subgroup and the broader dementia comparison share the same controls.

</details>

### Reference data

| Resource | Use |
| :--- | :--- |
| dbSNP 144 and human genome reference packages | Summary-statistic formatting and variant annotation |
| UCSC `hg38ToHg19.over.chain` | Conversion of specified GRCh38 GWAS inputs to GRCh37 |
| GRCh37 European LD panel and [LAVA partition](https://raw.githubusercontent.com/josefin-werme/LAVA/f0f641a06e0a264d298ddcd9670e080245f50227/support_data/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile) | Pair-specific SNP alignment and local genetic correlation across 2,495 regions |
| FUMA job outputs | SNP, locus, gene and GWAS Catalog annotation |
| GTEx v7 all-associations resource | GWAS–eQTL colocalisation across 48 tissues |
| Brain eQTL files and 1000 Genomes EUR PLINK reference | SMR follow-up |
| `CellChatDB.human` | Ligand–receptor reference for communication inference |

Downstream GWAS and GTEx v7 variant matching uses **GRCh37**. Preserve the downloaded reference versions and FUMA job settings with the analysis outputs.

<details>
<summary><strong>Input filenames and required fields</strong></summary>

**Processed source files used by the scripts**

- **Dementia object** — `GSE303823_rna_annotated.rds`.
- **Combined depression counts** — `GSE213982_combined_counts_matrix.mtx.gz`.
- **Cell/barcode identifiers** — `GSE213982_combined_counts_matrix_cells_columns.csv.gz`.
- **Gene identifiers** — `GSE213982_combined_counts_matrix_genes_rows.csv.gz`.
- **GTEx archive** — `GTEx_Analysis_v7_eQTL_all_associations.tar.gz`, containing the 48 tissue `*.allpairs.txt.gz` files.

**Fields used by each module**

| Input | Required fields |
| :--- | :--- |
| Prepared MTAG input | `SNP`, `CHR`, `BP`, `A2`, `A1`, `pval`, `N`, `FRQ`, `Z` |
| Full harmonised GWAS | `SNP`, `CHR`, `BP`, `A2`, `A1`, `beta`, `se`, `pval`, `N`, `FRQ`, `MAF` |
| LAVA harmonised GWAS | `SNP`, `CHR`, `BP`, `A1`, `A2`, `beta`, `se`, `N`, `MAF` |
| LAVA combined AD release | `variant_id`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `effect_allele_frequency` |
| MTAG output for colocalisation | `SNP`, `CHR`, `BP`, `mtag_beta`, `mtag_se`. Stage 6 also uses `A1`, `A2` |
| FUMA sentinel table | `SNP` and the `Top` signal label, read as `Signal.type` in R |
| GTEx allpairs | `gene_id`, `variant_id`, `slope`, `slope_se` |
| Seurat metadata | `sample`, `diagnosis`, `sex`, `cell.type`. Dementia preprocessing also reads `group` |

</details>

<a id="supplementary"></a>

## Supplementary materials

The [Supplementary directory](Supplementary/) contains seven PDF appendices. To retrieve them after cloning the code, run the following commands from the repository root.

```bash
git lfs install
git lfs pull --include="Supplementary/*.pdf"
```

| Appendix | Contents |
| :---: | :--- |
| 1 | [GWAS and MTAG](Supplementary/Supplementary%20Appendix%201_GWAS_MTAG.pdf) |
| 2 | [Trait–trait colocalisation](Supplementary/Supplementary%20Appendix%202_Trait_Colocalisation.pdf) |
| 3 | [Depression and eQTL colocalisation](Supplementary/Supplementary%20Appendix%203_Depression_eQTL.pdf) |
| 4 | [Dementia, cognition and eQTL colocalisation](Supplementary/Supplementary%20Appendix%204_Dementia_Cognition_eQTL.pdf) |
| 5 | [Cell types and gene expression](Supplementary/Supplementary%20Appendix%205_Cell_Types_Expression.pdf) |
| 6 | [Co-expression and enrichment](Supplementary/Supplementary%20Appendix%206_Coexpression_Enrichment.pdf) |
| 7 | [CellChat and virtual knockout](Supplementary/Supplementary%20Appendix%207_CellChat_Virtual_Knockout.pdf) |

<a id="availability"></a>

## Availability, citation and licence

The [analysis code](https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis) is available under the [MIT License](LICENSE), copyright 2025 Hexiao-DING. Obtain the [source datasets](#data) and reference files from their providers under the applicable access and reuse terms.

When reusing the code, cite the commit or release, source datasets and methods used in your analysis. For local genetic correlation, cite Werme J, van der Sluis S, Posthuma D and de Leeuw CA. [An integrated framework for local genetic correlation analysis](https://doi.org/10.1038/s41588-022-01017-y). *Nature Genetics* **54**, 274–282 (2022).

<details>
<summary><strong>Method documentation</strong></summary>

| Component | Documentation |
| :--- | :--- |
| GWAS preparation | [MungeSumstats](https://bioconductor.org/packages/MungeSumstats/) |
| Multi-trait analysis | [MTAG](https://github.com/JonJala/mtag) |
| Local genetic correlation | [LAVA](https://github.com/josefin-werme/LAVA) · [Study version](https://github.com/josefin-werme/LAVA/tree/f0f641a06e0a264d298ddcd9670e080245f50227) · [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) |
| Annotation | [FUMA](https://fuma.ctglab.nl/) |
| Colocalisation | [coloc](https://chr1swallace.github.io/coloc/) |
| Expression-based follow-up | [SMR](https://yanglab.westlake.edu.cn/software/smr/) |
| Single-nucleus preprocessing | [Seurat](https://satijalab.org/seurat/), [Harmony](https://github.com/immunogenomics/harmony) |
| Differential expression | [MAST](https://bioconductor.org/packages/MAST/), [muscat](https://bioconductor.org/packages/muscat/), [edgeR](https://bioconductor.org/packages/edgeR/) |
| Co-expression | [hdWGCNA](https://smorabit.github.io/hdWGCNA/) |
| Communication | [CellChat](https://github.com/jinworks/CellChat) |
| Virtual perturbation | [scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk) |

</details>

<a id="authors-and-contact"></a>

## Authors and contact

| Name | Affiliation | Role |
| :--- | :--- | :--- |
| Na Li | Sichuan University | Data analysis |
| Hexiao Ding | The Hong Kong Polytechnic University | Data analysis |
| Jung Sun Yoo | The Hong Kong Polytechnic University | Principal investigator and supervisor |

For research collaborations, contact **Prof. Jung Sun Yoo** at [jungsun.yoo@polyu.edu.hk](mailto:jungsun.yoo@polyu.edu.hk) or visit [MI² Lab](https://mi2-lab.com/). We welcome questions, comments and reproducibility reports through [GitHub Issues](https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis/issues).

[↑ Back to the workflow](#repository)
