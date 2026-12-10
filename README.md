# Exercise interventions and executive function in children and adolescents with ADHD

## Scope and status

This archive contains the supplied arm-level analysis dataset and the available R/R Markdown scripts for the multivariate network meta-analysis (MV-NMA), multi-criteria decision analysis (MCDA), inconsistency assessment, prior sensitivity, age meta-regression, and non-CIE leave-one-study-out (LOSO) analysis. It is an archive of available materials, not a fully execution-validated reproduction of every result in the manuscript. No models were refitted when assembling this archive. The supplied META.txt and historical DIC CSV are preserved byte-for-byte. The scripts have been adapted only to remove personal computer paths and use relative input/output paths (the optional historical CIE run path is blank). The UME script has been given an English filename. Statistical specifications have not been changed.

## Data and execution

Extract the archive into a writable directory and set that directory as the RStudio working directory. Install R, JAGS 4.x and the R packages specified in the respective scripts. R 4.4.1 is reported in the manuscript; exact historical package versions and RNG states are not supplied. Some scripts install missing packages. New seed manifests and session information are written by the relevant scripts. Historical outputs need not match a newly seeded run bit-for-bit. The output root is `outputs/`.

- `META.txt`: tab-delimited, 71 rows (32 study IDs), 11 columns. `study` is the original analysis identifier; `treat` is the treatment node (CON, AE, CIE, MCT or SBE). For each domain (WM, IC, CF), `mean_`, `sd_` and `n_` denote the post-intervention arm mean as coded for analysis, SD and sample size. Empty fields denote unavailable outcomes. No individual participant records are included. Higher coded means are intended to favor better performance; see the data audit below.
- `MVNMA_20261130.Rmd`: main analysis and related secondary analyses. Run the main model and subsequent relevant chunks in order. The nine-covariate meta-regression chunk requires an augmented META.txt with the covariates listed in the code; the supplied outcome-only file does not contain them. Do not silently substitute zeros. 
- `M1_HN05_LKJ1.Rmd` to `M4_HN10_LKJ2.Rmd`: four alternative-prior models. Run each separately before running `PriorSensitivity_Compare.Rmd`.
- `Wishart_reference_from_Report7.csv`: reference-model estimates transcribed from the historical MVNMA_MCDA_Report(7), rather than newly estimated; supplied to support the prior-comparison script.
- `UME_Analysis_DICfixed.R`: Bayesian inconsistency assessment; inspect its output and optional historical main-model report dependency.
- `Age_MVNMA_metareg.R`: age meta-regression. Requires the original `Age_covariate_review.csv` with `study` and `cov_Age` columns, or an augmented META.txt with the age column. The original age table is not included; do not infer missing ages.
- `NonCIE_LOSO_OneClick.R`: refits the full model and 22 non-CIE omission scenarios at r=0.5; also generates publication exports. The optional previous CIE output directory is left blank.
- `NonCIE_LOSO_Publication.R`: regenerates publication tables/figures from the non-CIE LOSO output CSVs; does not fit models. Specify `input_dir` if automatic folder detection fails.
- `DIC_raw_numeric_all_r_values_posthoc.csv`: historical DIC results for the three assumed correlations; not a new output from this archive.

The standalone scripts for CIE-containing study omissions, simultaneous three-study exclusion and MCDA utility differences are not separately included in this archive. The original covariate inputs and full historical output files are not included. Consult the supplementary methods and tables for their reported specifications and results.

## Static data audit and unresolved checks

The supplied file has 32 studies, 71 arms (CON 26, AE 10, CIE 10, MCT 13, SBE 12), 132 complete observed arm-outcome triplets (IC 57, WM 41, CF 34), and no duplicate study-treatment keys. Study counts by domain: IC 26, WM 18, CF 15. All reported SDs are positive. All 132 outcome records match the latest Supplementary Table S2a on absolute post-intervention mean and SD after matching study aliases. Four sample-size fields for Sun 2024 differ: SBE IC and WM n=11 in META.txt versus 16 in S2a; CON IC and WM n=15 versus 18. The maximum available outcome sample size per arm sums to 1548 in META.txt and 1556 in S2a. Neither is necessarily the total randomized sample of 1593. Liu 2025 Posner invalid-trial reaction times are positive in META.txt, although lower reaction time ordinarily denotes better performance. These issues require author verification before public release; the archive retains the supplied original values, not corrected or newly fitted values.

The archive is provided for author review prior to deposit. No license or repository identifier has been assigned. No claim is made that every manuscript result has been independently reproduced.
