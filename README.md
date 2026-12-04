# Depression and IBS Multi-omics / Genetic Comorbidity Analysis

This repository contains scripts for genetic comorbidity and multi-omics analyses of depression and irritable bowel syndrome (IBS). Workflows cover summary-statistic preparation, genetic correlation, Mendelian randomization (MR), multi-trait analysis of GWAS (MTAG), conditional association, gene and tissue enrichment, transcriptome- and proteome-wide association, colocalization, and cross-method integration.

## Repository Structure

| Directory or file | Contents and purpose |
| --- | --- |
| `MR+LDSC+%E6%A0%BC%E5%BC%8F%E8%BD%AC%E6%8D%A2/` | LDSC-compatible data cleaning, bidirectional MR, LDSC and HDL correlations, MTAG conversion/execution/validation, COJO and FastBAT preparation, MAGMA, and local FUMA parsing. The percent-encoded directory name represents the existing UTF-8 folder name. |
| `depression/` | Depression workflows for four-method intersection, external validation, FUSION TWAS and summaries, SMR, PWAS, LDSC-SEG, BLISS, brain colocalization, second-stage intersection, GTEx v8 single-gene MR, and eQTLGen cis-eQTL MR. |
| `IBS/` | IBS workflows for input preparation, MTAG conversion, COJO, FastBAT, MAGMA, FUMA extraction, four-way intersection, FinnGen rsID validation, TWAS, SMR, LDSC-SEG, PWAS, BLISS, colocalization, and multi-omics integration. |
| Top-level `gtexV8.R` | Bidirectional single-gene MR using GTEx v8 eQTLs across the configured depression and IBS GWAS datasets. |
| Top-level `cis%E4%BB%A3%E7%A0%81.R` | Bidirectional cis-eQTL MR and per-gene and cross-gene result summaries. The percent-encoded filename represents the existing UTF-8 filename. |

### `MR+LDSC+%E6%A0%BC%E5%BC%8F%E8%BD%AC%E6%8D%A2/`

| Script | Purpose |
| --- | --- |
| `01_Data_Cleaning_Format_Conversion.R` | Clean depression and IBS GWAS summary statistics and export COJO, LDSC, and FastBAT formats. |
| `02_Bidirectional_MR_Depression_IBS.R` | Run bidirectional MR between depression and IBS. |
| `03_LDSC_Genetic_Correlation.sh` | Prepare summary statistics and estimate genetic correlation with LDSC. |
| `04_HDL_Heritability_Correlation.sh` | Estimate SNP heritability and genetic correlation with HDL. |
| `05_LDSC_to_MTAG_Format.R` | Convert GWAS summary statistics to MTAG input format. |
| `06_MTAG_Execution.sh` | Run MTAG with depression and IBS summary statistics. |
| `06_MTAG_Validation_Visualization.R` | Compare original and MTAG results, calculate evidence summaries, and generate Miami and QQ plots. |
| `07_MTAG_to_COJO_FastBAT.R` | Convert MTAG results to COJO and FastBAT input formats. |
| `08_MAGMA_Analysis.sh` | Run MAGMA gene-level association analysis. |
| `09_COJO_Analysis.sh` | Run GCTA-COJO conditional and joint association analysis. |
| `10_FastBAT_Analysis.sh` | Run GCTA-FastBAT gene-set analysis. |
| `11_FUMA_Local_Parsing.R` | Parse locally downloaded FUMA result files. |

### `depression/`

| Script | Purpose |
| --- | --- |
| `1_Four_Method_Intersection.R` | Identify genes shared across four analysis methods. |
| `2_External_Validation_Intersection.R` | Intersect candidate genes with external validation results. |
| `3_TWAS_Brain_Visualization.R` | Visualize brain-tissue TWAS associations for selected genes. |
| `3_TWAS_Core_Gene_Extraction.R` | Extract core genes from summarized TWAS results. |
| `3_TWAS_FUSION_Pipeline.sh` | Run FUSION TWAS across configured tissues. |
| `3_TWAS_Summary.sh` | Combine tissue-level TWAS results and calculate summary statistics. |
| `4_SMR_Data_Conversion.R` | Convert MTAG summary statistics to SMR format. |
| `4_SMR_FDR_Correction.R` | Apply FDR correction to SMR results. |
| `4_SMR_Gene_ID_Preparation.R` | Prepare gene identifiers for SMR analyses. |
| `5_SMR_Pipeline.sh` | Run SMR across configured tissues. |
| `6_PWAS_Extract_Results.R` | Extract selected gene results from PWAS output. |
| `6_PWAS_Pipeline.sh` | Run the configured PWAS workflow. |
| `7_LDSC_SEG_FDR_Visualization.R` | Apply FDR correction and visualize LDSC-SEG results. |
| `7_LDSC_SEG_Format_Conversion.sh` | Format summary statistics for LDSC-SEG. |
| `7_LDSC_SEG_ImmGen.sh` | Run LDSC-SEG using ImmGen cell-type annotations. |
| `7_LDSC_SEG_MultiTissue.sh` | Run multi-tissue LDSC-SEG. |
| `8_BLISS_Core_Gene_Extraction.R` | Extract candidate genes from BLISS results. |
| `8_BLISS_Pipeline.sh` | Run BLISS for configured depression summary statistics. |
| `9_COLOC_Brain_Analysis.R` | Test colocalization between depression GWAS and GTEx v7 eQTL data in brain and gut tissues. |
| `10_Second_Intersection_Extraction.R` | Extract a second-stage intersection of candidate genes. |
| `11_GTEx_V8_Single_Gene_MR.R` | Run bidirectional MR using GTEx v8 single-gene eQTLs. |
| `12_cis_eQTL_MR.R` | Extract cis-eQTL records and run bidirectional MR with disease GWAS data. |

### `IBS/`

| Script | Purpose |
| --- | --- |
| `00_prepare_all_inputs.R` | Prepare input files for IBS analysis workflows. |
| `01_mtag_to_cojo_fastbat.R` | Convert IBS MTAG results to COJO and FastBAT formats. |
| `02_cojo.sh` | Run GCTA-COJO analysis. |
| `03_fastbat.sh` | Run GCTA-FastBAT analysis. |
| `04_extract_magma_from_fuma.sh` | Extract MAGMA results from FUMA output. |
| `05_four_way_intersection.R` | Identify genes shared across four analysis methods. |
| `06_validate_rsid_finngen.R` | Validate variant identifiers against FinnGen results. |
| `07_IBS_MTAG_to_COJO_FastBAT.R` | Prepare IBS MTAG results for COJO and FastBAT. |
| `07_prepare_inputs.R` | Prepare IBS workflow inputs. |
| `07_twas_fusion.sh` | Run FUSION TWAS for IBS. |
| `08_IBS_MAGMA_Analysis.sh` | Run IBS MAGMA gene-level analysis. |
| `08_smr_alltissue.sh` | Run SMR across tissues. |
| `08b_run_ldsc_seg.sh` | Format IBS MTAG summary statistics and run LDSC-SEG. |
| `09_IBS_COJO_Analysis.sh` | Run IBS GCTA-COJO analysis. |
| `09_pwas.sh` | Run the primary IBS PWAS workflow. |
| `09b_pwas_plasma.sh` | Run plasma PWAS. |
| `09b_pwas_regions.sh` | Run region-level PWAS. |
| `10_IBS_FastBAT_Analysis.sh` | Run IBS GCTA-FastBAT analysis. |
| `10_bliss.sh` | Run BLISS with configured pQTL models. |
| `11_coloc.R` | Perform IBS colocalization analysis. |
| `12_ldsc_seg_figures.R` | Summarize and visualize IBS LDSC-SEG results. |
| `13_multiomics_heatmap.R` | Generate a multi-omics heatmap. |
| `14_multiomics_crossval_brain_gut.R` | Cross-validate multi-omics signals across brain and gut datasets. |

## Requirements

- R and Rscript, plus the packages used by the selected workflow. Common dependencies include `TwoSampleMR`, `ieugwasr`, `MRPRESSO`, `data.table`, `dplyr`, `tidyr`, `ggplot2`, `grid`, `scales`, `GenomicRanges`, `org.Hs.eg.db`, `forestploter`, `coloc`, `ComplexHeatmap`, and `circlize`.
- Bash and standard Unix utilities, including `awk`, `gzip`/`zgrep`, `sed`, and `tee`; some workflows also require Python.
- External tools as required by each workflow: LDSC (including LDSC-SEG), HDL, MTAG, MAGMA, GCTA (COJO and FastBAT), PLINK, FUSION, SMR, BLISS, CrossMap, and FUMA result exports.
- Input GWAS and eQTL summary statistics, LD reference panels, genome-build chain files, tissue weights, and annotation resources. These datasets and tools are not included.

The source scripts do not define one pinned software environment. Check the original tool documentation and study-specific input definitions before running a workflow.

## Configure and Run

1. Obtain the required input datasets and reference resources from their original sources. Keep large data files outside version control.
2. Update the absolute `/path/to/...` configuration values near the top of each script to match local data directories and tool installations. Scripts that call `cd` or `setwd()` use absolute paths for data and output locations.
3. Install the R packages and command-line tools required by the selected workflow.
4. Run the script from a shell. For example:

   ```sh
   Rscript path/to/script.R
   bash path/to/script.sh
   ```

5. Review logs, quality-control outputs, and results before using downstream steps. Numbered filenames indicate the intended order within several workflows; not every script runs independently.

## Data and Outputs

Study data, reference panels, and generated results are excluded by `.gitignore`. Confirm genome build, ancestry, sample-size definitions, and column names for each dataset before running analyses.
