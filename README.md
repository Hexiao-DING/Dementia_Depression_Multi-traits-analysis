# Shared genetic signals across multiple dementia and depression phenotypes with concordant neuronal expression changes

**Na Li (Sichuan University) · Hexiao Ding (HK PolyU) · Jung Sun Yoo (HK PolyU)**

[MI² Lab (Molecular Imaging & Intelligence Laboratory)](https://mi2-lab.com/)  
Department of Health Technology and Informatics, The Hong Kong Polytechnic University


This repository contains the code for multi-trait genetic and single-nucleus transcriptomic analyses of dementia and depression. The workflow covers GWAS harmonisation, MTAG, functional annotation, colocalisation, differential expression, co-expression networks, cell communication and virtual gene perturbation.

[Repository](#repository) · [Data](#data) · [Requirements](#requirements) · [Installation](#installation) · [Analysis guide](#analysis-guide) · [Authors and contact](#authors-and-contact) · [Availability](#availability)

---

<a id="repository"></a>
## Repository organisation

Scripts are grouped by analysis stage. R is used for GWAS preparation, colocalisation and transcriptomic analyses; Python is used for FUMA post-processing and catalogue searches. Command files describe the MTAG and SMR workflows.

| Stage | Directory | Role |
| :--- | :--- | :--- |
| [**01**](#stage-1) | [GWAS quality control](Step%201.%20Quality%20control_GWAS/) | Prepare harmonised summary statistics and MTAG inputs |
| [**02**](#stage-2) | [Multi-trait analysis and LAVA analyses](Step%202.%20MTAG_Linux%20command/) | Generate trait-specific MTAG estimates and LAVA genetic correlations for phenotype pairs |
| [**03**](#stage-3) | [Functional annotation](Step%203.%20Functional%20mapping%20and%20annotation%20%28FUMA%29/) | Process FUMA outputs and compare SNP associations across traits |
| [**04**](#stage-4) | [Catalogue review and SMR](Step%204.%20Novel%20loci%20definition%20and%20replication/) | Review previous associations and perform expression-based follow-up |
| [**05**](#stage-5) | [Trait–trait colocalisation](Step%205.%20Trait-trait%20colocalisation%20analysis/) | Evaluate regional sharing between MTAG association profiles |
| [**06**](#stage-6) | [GWAS–eQTL colocalisation](Step%206.%20trait-eQTL%20colocalisation%20analysis/) | Test trait-specific signals against GTEx v7 gene–tissue associations |
| [**07**](#stage-7) | [Single-nucleus analysis](Step%207.%20Single-cell%20RNA%20analysis/) | Analyse expression, co-expression, inferred communication and virtual perturbation |

Stages 1–3 prepare the genetic data for catalogue review, SMR and trait–trait colocalisation. Stage 6 connects selected genetic regions to eQTL profiles. Stage 7 analyses independent brain transcriptomic cohorts to examine gene expression and cellular networks.

### Supplementary materials

The [Supplementary](Supplementary/) directory contains seven PDF appendices with supporting material for the analyses. These materials are shared to support transparency and independent scrutiny by the research community and the wider public. Comments, questions and critical review are welcome through [GitHub Issues](https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis/issues).

<a id="data"></a>
## Data sources

The study includes **six dementia-related GWAS phenotypes, three depression-related GWAS phenotypes and cognitive performance**.

### GWAS summary statistics

The `Code` column gives the identifiers used in the existing scripts and filenames. Phenotype names describe the corresponding source datasets.

| Code | Phenotype | Source | Total N; cases / controls | Study |
| :--- | :--- | :--- | :--- | :--- |
| `DD` | Maternal history of depression (MHD) | [GCST90476922](https://www.ebi.ac.uk/gwas/studies/GCST90476922) | 315,668; 31,025 / 284,643 | [Verma et al., 2024](https://doi.org/10.1126/science.adj1182) |
| `MDD` | Self-reported depression (SRD) | [GCST90468123](https://www.ebi.ac.uk/gwas/studies/GCST90468123) | 394,626; not separately reported | [Loya et al., 2025](https://doi.org/10.1038/s41588-024-02044-7) |
| `MADD` | Mixed anxiety and depressive disorder, ICD-10 F41.2 | [GCST90225526](https://www.ebi.ac.uk/gwas/studies/GCST90225526) | 502,480; 3,769 / 498,711 | [Brasher et al., 2023](https://doi.org/10.1111/gbb.12851) |
| `DEM` | Dementia | [FinnGen F5_DEMENTIA](https://r12.risteys.finngen.fi/endpoints/F5_DEMENTIA) | 494,845; 24,864 / 469,981 | [Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8) |
| `AD` | Alzheimer's disease or family history of Alzheimer's disease | [GCST90012877](https://www.ebi.ac.uk/gwas/studies/GCST90012877) | 472,868; composite sample | [Schwartzentruber et al., 2021](https://doi.org/10.1038/s41588-020-00776-w) |
| `VD` | Vascular dementia | [FinnGen F5_VASCDEM](https://r12.risteys.finngen.fi/endpoints/F5_VASCDEM) | 479,108; 3,624 / 475,484 | [Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8) |
| `LBD` | Lewy body dementia, discovery WGS | [GCST90001390](https://www.ebi.ac.uk/gwas/studies/GCST90001390) | 6,618; 2,591 / 4,027 | [Chia et al., 2021](https://doi.org/10.1038/s41588-021-00785-3) |
| `FD` | Frontotemporal lobar degeneration with TDP-43 pathology (FTLD-TDP) | [GCST90558311](https://www.ebi.ac.uk/gwas/studies/GCST90558311) | 4,138; 985 / 3,153 | [Pottier et al., 2025](https://doi.org/10.1038/s41467-025-59216-0) |
| `UD` | Unspecified dementia | [FinnGen F5_DEMNAS](https://r12.risteys.finngen.fi/endpoints/F5_DEMNAS) | 475,369; 5,388 / 469,981 | [Kurki et al., 2023](https://doi.org/10.1038/s41586-022-05473-8) |
| `CP` | Cognitive performance | [GCST006572](https://www.ebi.ac.uk/gwas/studies/GCST006572) | 257,841; quantitative phenotype | [Lee et al., 2018](https://doi.org/10.1038/s41588-018-0147-3) |

All GWAS datasets are of European ancestry. The FinnGen endpoints represent Finnish participants; the SRD and MADD datasets are from UK Biobank. The FinnGen filenames in Stage 1 identify release R12.

**Identifier convention.** The GWAS filename code `MDD` refers to **self-reported depression**. In Stage 7, `MDD` denotes the **major depressive disorder transcriptomic cohort**. Some FUMA filenames additionally use `MD` for MADD and `D` for DEM.

**Sample definitions.** The AD dataset combines clinical case–control and family-history samples. Vascular and unspecified dementia are included within the broader FinnGen dementia endpoint. The FTLD-TDP count follows the publication and catalogue; deposited summary-statistic metadata reports a total of 4,128.

### Single-nucleus RNA sequencing

| Accession | Cohort and tissue | Cases / controls | Study |
| :--- | :--- | :--- | :--- |
| [GSE213982](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213982) | Female MDD cohort; dorsolateral prefrontal cortex, BA9 | 20 / 18 | [Maitra et al., 2023](https://pubmed.ncbi.nlm.nih.gov/37217515/) |
| [GSE144136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144136) | Male MDD cohort; dorsolateral prefrontal cortex, BA9 | 17 / 16 | [Nagy et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32341540/); [Lutz et al., 2021](https://pubmed.ncbi.nlm.nih.gov/33602921/) |
| [GSE303823](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303823) | Dementia cohort; prefrontal cortex | 16 / 4 | [Chia et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40826098/) |

The combined MDD cohort comprises **37 cases and 34 controls** after the documented male-sample exclusions, `M25` and `M24_2`. The dementia cohort comprises six donors with dementia with Lewy bodies, six with Parkinson's disease dementia and four with Alzheimer's disease, compared with four cognitively unimpaired controls. The AD subgroup uses the four AD donors and the same four controls.

The dementia input is the annotated object `GSE303823_rna_annotated.rds`. Depression counts are read from the combined matrix distributed under GSE213982, with sample metadata obtained from both depression GEO series.

<details>
<summary>Processed dataset sizes</summary>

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
| FUMA job outputs | SNP, locus, gene and GWAS Catalog annotation |
| GTEx v7 all-associations resource | GWAS–eQTL colocalisation across 48 tissues |
| Brain eQTL files and 1000 Genomes EUR PLINK reference | SMR follow-up |
| `CellChatDB.human` | Ligand–receptor reference for communication inference |

Downstream GWAS and GTEx v7 variant matching uses **GRCh37**. Preserve the downloaded reference versions and FUMA job settings with the analysis outputs.

<details>
<summary>Input filenames and required fields</summary>

**Processed source files used by the scripts**

- Dementia object: `GSE303823_rna_annotated.rds`.
- Combined depression counts: `GSE213982_combined_counts_matrix.mtx.gz`.
- Cell/barcode identifiers: `GSE213982_combined_counts_matrix_cells_columns.csv.gz`.
- Gene identifiers: `GSE213982_combined_counts_matrix_genes_rows.csv.gz`.
- GTEx archive: `GTEx_Analysis_v7_eQTL_all_associations.tar.gz`, containing the 48 tissue `*.allpairs.txt.gz` files.

**Fields used at module boundaries**

| Input | Required fields |
| :--- | :--- |
| Prepared MTAG input | `SNP`, `CHR`, `BP`, `A2`, `A1`, `pval`, `N`, `FRQ`, `Z` |
| Full harmonised GWAS | `SNP`, `CHR`, `BP`, `A2`, `A1`, `beta`, `se`, `pval`, `N`, `FRQ`, `MAF` |
| MTAG output for colocalisation | `SNP`, `CHR`, `BP`, `mtag_beta`, `mtag_se`; Stage 6 also uses `A1`, `A2` |
| FUMA sentinel table | `SNP` and the `Top` signal label, read as `Signal.type` in R |
| GTEx allpairs | `gene_id`, `variant_id`, `slope`, `slope_se` |
| Seurat metadata | `sample`, `diagnosis`, `sex`, `cell.type`; dementia preprocessing also reads `group` |

</details>

<a id="requirements"></a>
## Software requirements

| Component | Requirements |
| :--- | :--- |
| R analyses | R and the packages listed below; Stage 7 uses Seurat v5 layer functions |
| Python post-processing | Python 3, `pandas`, `numpy` |
| MTAG | Separate Python 2.7 environment; `numpy`, `scipy`, `pandas`, `argparse`, `bitarray`, `joblib` |
| Command-line workflows | Linux/WSL for the MTAG instructions; SMR executable appropriate to the selected environment |
| Annotation | Access to the FUMA web service |
| Supplementary files | Git LFS for the PDF appendices |

The scripts use local Windows paths and Linux/WSL command examples. Adjust the file paths and CellChat parallel plan for your operating system.

<details>
<summary>R dependencies by analysis</summary>

| Analysis | Main packages |
| :--- | :--- |
| GWAS QC | `data.table`, `dplyr`, `httr`, `MungeSumstats`, `rtracklayer`, `GenomicRanges`, `IRanges` |
| Genome references | `SNPlocs.Hsapiens.dbSNP144.GRCh37`, `SNPlocs.Hsapiens.dbSNP144.GRCh38`, `BSgenome.Hsapiens.1000genomes.hs37d5`, `BSgenome.Hsapiens.NCBI.GRCh38` |
| Colocalisation | `coloc`, `DBI`, `duckdb` |
| Single-nucleus processing | `Seurat`, `Matrix`, `GEOquery`, `harmony`, `SingleCellExperiment`, `scater` |
| Differential expression | `MAST`, `muscat`, `edgeR`, `limma` |
| Network analysis | `hdWGCNA`, `WGCNA`, `CellChat`, `scTenifoldKnk`, `igraph`, `future` |
| Tables and visualisation | `tidyverse`, `openxlsx`, `writexl`, `readxl`, `ggrepel`, `patchwork`, `cowplot`, `ComplexHeatmap`, `viridis`, `qs` |

The Stage 7 setup script additionally loads plotting and analysis helpers. Review its `library()` calls when preparing the environment. Use CRAN for CRAN packages, Bioconductor for Bioconductor packages, and the relevant project's installation instructions for development packages.

</details>

**Computing resources.** GTEx v7 allpairs processing requires space for the archive, extracted tissue files and temporary database. Single-nucleus network analyses require memory appropriate to the selected matrix; the virtual-perturbation script converts its selected counts to a dense matrix.

<a id="installation"></a>
## Installation and configuration

### 1. Download the code

Clone the repository in Bash. The supplementary PDFs can be downloaded separately with Git LFS.

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis.git
cd Dementia_Depression_Multi-traits-analysis
```

To retrieve the PDFs later:

```bash
git lfs install
git lfs pull --include="Supplementary/*.pdf"
```

### 2. Prepare the analysis environments

For the Python post-processing scripts:

```bash
conda create -n dementia_depression_py python=3.10 pandas numpy -y
conda activate dementia_depression_py
```

For the core R modules covering GWAS preparation and colocalisation:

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

For Stage 7, add the single-nucleus packages listed above. Use the maintained installation instructions for [hdWGCNA](https://smorabit.github.io/hdWGCNA/), [CellChat](https://github.com/jinworks/CellChat) and [scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk), together with the libraries loaded in `Step7-scRNA_analysis_Rset.R`.

Follow the [MTAG installation instructions](https://github.com/JonJala/mtag) and `Step2-MTAG_linux.txt` for its separate Python 2.7 environment.

### 3. Configure inputs and analysis selections

Before executing a module, set its local paths and create the required output directories. Coordinate the following settings across modules:

- **GWAS inputs.** Set source column mappings, genome builds and sample-size fields.
- **Trait pairs.** Align MTAG input order, FUMA job mappings, Stage 5 `analysis_list` and Stage 6 `selected_pairs`.
- **Transcriptomic inputs.** Set the object name, cohort, diagnosis labels, donor identifiers, sex coding and output directory.
- **Follow-up analyses.** Set eQTL and reference paths, network parameters and `target_gene` for virtual perturbation.

<a id="analysis-guide"></a>
## Analysis guide

<a id="stage-1"></a>
### 01. Prepare GWAS summary statistics

Run the relevant blocks in `Step1-QC_GWAS_DEMtraits.R`, `Step1-QC_GWAS_DDtraits.R` and `Step1-QC_GWAS_Finngen.R` after adapting their source-field mappings.

The scripts standardise variant identifiers and association fields, derive effects or uncertainty where needed, calculate frequency/Z-statistic fields, and call `MungeSumstats::format_sumstats()`. Specified GRCh38 sources are converted to GRCh37 with `rtracklayer::liftOver()`.

**Inputs:** accession-specific GWAS files and genome references.  
**Outputs:** summary-statistic files formatted for MTAG and LDSC, together with full harmonised GWAS tables for downstream analyses.

<a id="stage-2"></a>
### 02. Run MTAG for the selected phenotype pairs

`Step2-MTAG_linux.txt` documents the environment and command sequence. MTAG produces one association table per trait in each joint analysis. Maintain the trait order when passing these tables to later stages.

Activate the separate Python 2.7 environment and run the following command from the directory containing the external MTAG installation's `mtag.py`. This template uses prepared inputs and the historical `MDD` identifier for the SRD GWAS:

```bash
python mtag.py \
  --sumstats "/path/to/MTAGMDDsummary.txt,/path/to/MTAGADsummary.txt" \
  --out "/path/to/MTAG_results/MDD_AD/mtag_results" \
  --n_min 0.0 \
  --force \
  --stream_stdout
```

**Inputs:** prepared summary statistics for one trait pair.  
**Outputs:** `mtag_results_trait_1.txt`, `mtag_results_trait_2.txt` and the run log under the selected pair directory.

`--n_min 0.0` disables the sample-size-ratio filter. `--force` permits estimation when an input trait's mean chi-square is below 1.02; inspect the diagnostic log for those runs.

<a id="stage-3"></a>
### 03. Process FUMA annotation outputs

Submit the association files to [FUMA](https://fuma.ctglab.nl/) and download each job's outputs. After configuring the script paths, start the first processing step from this repository's root:

```bash
conda activate dementia_depression_py
python "Step 3. Functional mapping and annotation (FUMA)/Step3-FUMA_1_Table_creating.py"
```

Continue through the configured scripts in this order:

1. Assemble pair-specific SNP/locus annotation tables.
2. Merge tables by target trait.
3. Compare associations with the corresponding original GWAS and remove failed SNP–trait entries.
4. Complete the additional FUMA jobs expected under `4_FUMA_for_ld/`, then parse their independent-SNP annotations.
5. Add partner-trait MTAG statistics to the final inspection tables.

The original-GWAS filter uses `P ≤ 0.01` and effect-direction agreement after accounting for matched or swapped alleles. Partner-trait inspection records whether an included MTAG association reaches `P < 5 × 10⁻⁸`.

**Inputs:** downloaded FUMA tables, original GWAS statistics and pair-specific MTAG outputs.  
**Outputs:** annotation, failure-list, filtered and partner-trait inspection CSVs.

<details>
<summary>FUMA script index</summary>

| Script | Function |
| :--- | :--- |
| `Step3-FUMA_1_Table_creating.py` | Assemble annotation tables and label lead SNPs `Top` |
| `Step3-FUMA_2_Merging_by_trait.py` | Combine pair-specific tables by target trait |
| `Step3-FUMA_3_Robust_filter.py` | Export failed original-GWAS checks and reasons |
| `Step3-FUMA_4_Delete_failed.py` | Remove matching failed SNP–trait rows |
| `Step3-FUMA_5_Unique_IndSNPs.py` | Parse independent SNPs defined in the additional FUMA jobs |
| `Step3-FUMA_6.1_ExamSNPs_dementia.py` | Add depression-related partner statistics |
| `Step3-FUMA_6.2_ExamSNPs_depression.py` | Add dementia/cognition partner statistics |

FUMA inputs include `leadSNPs.txt`, `IndSigSNPs.txt`, `snps.txt`, `annov.txt`, `GenomicRiskLoci.txt` and `genes.txt`. Retain the files and job settings together.

</details>

<a id="stage-4"></a>
### 04. Review catalogue evidence and run SMR follow-up

`Step4-NovelLoci_definition.py` searches phenotype terms in FUMA's `gwascatalog.txt` and returns matching genomic-locus identifiers. These matches support manual review of previously reported associations and locus boundaries.

`Step4-NovelLoci_replication_SMR.txt` contains commands for SMR follow-up using brain expression-summary data, GWAS statistics, a gene list and a PLINK-format 1000 Genomes EUR reference. The example includes a 1,000 kb cis window.

**Inputs:** FUMA catalogue annotations; GWAS, eQTL and LD resources for SMR.  
**Outputs:** catalogue-matched locus identifiers and SMR association output.

<a id="stage-5"></a>
### 05. Evaluate trait–trait colocalisation

`Step5-Coloc_Trait-Trait.R` applies **`coloc::coloc.abf()`** to paired regional MTAG profiles. It selects FUMA `Top` SNPs as sentinels and extracts ±200 kb windows. Regional screening requires a minimum original-GWAS P value of `5 × 10⁻⁴` or lower in at least one trait. All matched variants within retained windows enter the colocalisation analysis.

The model uses `p1 = p2 = 1 × 10⁻⁴` and `p12 = 5 × 10⁻⁶`. Cognitive performance is quantitative with `sdY = 1`; the other GWAS inputs are configured as case–control. The implementation requires at least two matched variants.

**Inputs:** FUMA sentinels, paired MTAG outputs and original GWAS statistics.  
**Outputs:** `coloc_<PAIR>.csv` and `coloc_<PAIR>_SNP.csv` containing regional H0–H4 probabilities and conditional variant-level probabilities.

`Step5-Coloc_Trait-Trait_sensitivity.R` generates prior-sensitivity plots for selected tests using the decision rule `H4 > 0.7`. The analysis assumes at most one causal variant per trait in each region. `SNP.PP.H4` describes variant probabilities conditional on a shared causal signal.

<a id="stage-6"></a>
### 06. Evaluate GWAS–eQTL colocalisation

`Step6-Coloc_GWAS-eQTL.R` analyses **all 48 GTEx v7 tissues** using the all-associations resource. Candidate variants from Stage 5 regions with `PP.H4 ≥ 0.7` define new ±200 kb windows. Each trait-specific MTAG profile is tested separately against each gene–tissue eQTL profile using the same priors as Stage 5. Expression is configured as quantitative with `sdY = 1`.

GRCh37 position/allele keys connect GWAS variants to GTEx identifiers. Matching allows allele-order swaps and single-nucleotide strand complements; ambiguous mappings are excluded. DuckDB queries the large tissue files. The eQTL input retains regional associations irrespective of individual-SNP significance.

**Inputs:** Stage 5 summaries, corresponding MTAG outputs and GTEx v7 allpairs files.  
**Outputs:** per-tissue tables, `coloc_GWAS_eQTL_all.csv`, the selected table `coloc_GWAS_eQTL_sig.csv`, and stored SNP-level records.

The selected summary uses `PP.H4 ≥ 0.8`; SNP-level records are stored for tests with `PP.H4 ≥ 0.7`. `Step6-Coloc_GWAS-eQTL_sensitivity.R` examines brain-tissue tests with `PP.H4 > 0.7`. Gene identifiers remain Ensembl IDs. Completion markers allow tissue-level resumption; use a fresh output directory after changing the analysis configuration.

<a id="stage-7"></a>
### 07. Analyse brain single-nucleus transcriptomes

`Step7-01scRNA_analysis_qc.R` prepares the dementia, AD-subgroup and MDD analysis objects. Published cell-type annotations are retained. Depression preprocessing includes log-normalisation, 3,000 variable genes and Harmony integration by donor sample. Downstream scripts use the dementia cohort as an example, with alternative inputs and settings for the AD subgroup and MDD cohort.

The major populations are astrocytes, endothelial cells, excitatory neurons, inhibitory neurons, microglia, oligodendrocytes and oligodendrocyte precursor cells. Ependymal or mixed/unknown annotations are excluded as specified in each module.

| Analysis | Input and unit | Implementation | Principal outputs |
| :--- | :--- | :--- | :--- |
| Differential expression | Log-normalised RNA; nuclei within each cell type | MAST with `sex` and `nFeature_RNA` covariates | Per-cell-type gene tables |
| Pseudobulk differential expression | Raw counts summed by cell type and donor | muscat/edgeR; `~ 0 + group_id + sex`; case-minus-control contrast | Donor-level differential-state tables |
| Co-expression | Metacells formed within cell type and donor | hdWGCNA signed networks; module eigengenes and connectivity | Modules, hub genes and network objects |
| Module comparisons | Cell-level module eigengenes; separate preservation analysis | Wilcoxon comparison; control-reference preservation with 250 permutations | Module comparison and preservation tables |
| Communication inference | Log-normalised RNA pooled by condition | CellChat with `CellChatDB.human` | Ligand–receptor and pathway network summaries |
| Virtual perturbation | Raw neuronal counts, separately by cell type and diagnosis | scTenifoldKnk with a configurable target gene | Differential-regulation tables and perturbation objects |

**Inputs:** cohort analysis objects with RNA counts, normalised expression, cell-type labels and donor metadata.  
**Outputs:** processed Seurat objects, gene/module tables, inferred network objects and analysis figures.

<details>
<summary>Single-nucleus script index and analysis settings</summary>

| Script | Function |
| :--- | :--- |
| `Step7-scRNA_analysis_Rset.R` | Load packages and configure the working directory |
| `Step7-01scRNA_analysis_qc.R` | Import data, join metadata and prepare cohort objects |
| `Step7-02scRNA_analysis_DGE.R` | Run both MAST and pseudobulk analyses |
| `Step7-03scRNA_analysis_hdWGCNA.R` | Construct and compare co-expression modules |
| `Step7-04scRNA_analysis_CellChat.R` | Infer and compare communication networks |
| `Step7-05scRNA_analysis_scTenifoldKnk.R` | Perform virtual network perturbation |

**Preprocessing.** Dementia nuclei are retained with `nFeature_RNA < 9000` and `nCount_RNA < 60000`. Depression thresholds depend on sample category:

| Category | UMI count | Detected genes | Mitochondrial fraction |
| :--- | :--- | :--- | :--- |
| Female v2 | `< 25,000` | `> 250` | `< 10%` |
| Female v3 | `< 120,000` | `> 350` | `< 10%` |
| Male | `< 35,000` | `> 350` | `< 10%` |

Both workflows use RNA log-normalisation with a scale factor of 10,000. Depression neighbour construction and UMAP use the first 20 Harmony dimensions, with `k.param = 30` and clustering resolution 0.7.

**Differential expression.** MAST uses `min.pct = 0.1`, `logfc.threshold = 0` and exports all tested genes. Up/Down labels use the returned `p_val_adj < 0.05` and absolute log2 fold change ≥0.25. Pseudobulk retains genes detected in more than ten cells before aggregation and runs `pbDS(method = "edgeR", min_cells = 10, filter = "both")`. Preserve each method's adjusted-P columns.

**Co-expression.** Gene selection requires expression in at least 1% of cells. Metacell settings are `k = 25`, `max_shared = 10` and `min_cells = 50`. Network powers are configured by cohort and cell type. The script exports module assignments and the top 20 hub genes per module.

**Communication.** CellChat uses `type = "triMean"`, `population.size = FALSE`, 100 bootstraps and a minimum group size of ten cells. The pathway-ranking comparison uses `do.stat = FALSE`.

**Virtual perturbation.** The supplied example selects excitatory and inhibitory neurons. It uses 10,000 variable genes, includes the target when present, skips groups with fewer than 500 cells and subsamples groups exceeding 10,000 cells. Network settings include `nc_nNet = 10`, `nc_nCells = 500` and seed 123.

</details>

<a id="authors-and-contact"></a>
## Authors and contact

| Name | Role |
| :--- | :--- |
| Li Na | Data analysis |
| Hexiao Ding | Data analysis |
| Jung Sun Yoo | Principal investigator and supervisor |

We welcome research collaborations. Please contact our principal investigator, **Prof. Jung Sun Yoo**, at [jungsun.yoo@polyu.edu.hk](mailto:jungsun.yoo@polyu.edu.hk).

Visit the [MI² Lab website](https://mi2-lab.com/) to learn more about our research.

<a id="availability"></a>
## Availability, citation and licence

**Code.** The analysis scripts are available in this [GitHub repository](https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis) under the [MIT License](LICENSE), copyright 2025 Hexiao-DING. Record the commit or release used when citing or reusing the code.

**Data.** GWAS and GEO accessions are linked in the data tables. Large source datasets and reference resources are obtained separately from their providers and remain subject to their original access and reuse terms.

**Citation.** Cite the repository version used, the relevant source datasets and the method publications associated with the analyses performed.

<details>
<summary>Method documentation</summary>

| Component | Documentation |
| :--- | :--- |
| GWAS preparation | [MungeSumstats](https://bioconductor.org/packages/MungeSumstats/) |
| Multi-trait analysis | [MTAG](https://github.com/JonJala/mtag) |
| Annotation | [FUMA](https://fuma.ctglab.nl/) |
| Colocalisation | [coloc](https://chr1swallace.github.io/coloc/) |
| Expression-based follow-up | [SMR](https://yanglab.westlake.edu.cn/software/smr/) |
| Single-nucleus preprocessing | [Seurat](https://satijalab.org/seurat/), [Harmony](https://github.com/immunogenomics/harmony) |
| Differential expression | [MAST](https://bioconductor.org/packages/MAST/), [muscat](https://bioconductor.org/packages/muscat/), [edgeR](https://bioconductor.org/packages/edgeR/) |
| Co-expression | [hdWGCNA](https://smorabit.github.io/hdWGCNA/) |
| Communication | [CellChat](https://github.com/jinworks/CellChat) |
| Virtual perturbation | [scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk) |

</details>

For questions about the code or to report an issue, use [GitHub Issues](https://github.com/Hexiao-DING/Dementia_Depression_Multi-traits-analysis/issues).
