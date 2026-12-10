# Exercise interventions and executive function in children and adolescents with ADHD

## Overview

This repository accompanies a Bayesian multivariate network meta-analysis (MV-NMA) of exercise interventions for executive function in children and adolescents with attention-deficit/hyperactivity disorder (ADHD). The analysis includes 32 randomized controlled trials and 71 study arms across three executive-function domains: inhibitory control (IC), working memory (WM), and cognitive flexibility (CF).

The repository contains arm-level analysis data, R/JAGS scripts, and reference results for the main analysis, multi-criteria decision analysis (MCDA), network inconsistency assessment, prior sensitivity analyses, meta-regression, and leave-one-study-out (LOSO) analyses of studies without a CIE arm.

## Data

`META.txt` is a tab-delimited dataset containing 71 study arms and 132 observed arm-level outcomes (IC: 57; WM: 41; CF: 34).

| Variable | Description |
| --- | --- |
| `study` | Study identifier |
| `treat` | Intervention node |
| `mean_WM`, `mean_IC`, `mean_CF` | Post-intervention means as coded for analysis |
| `sd_WM`, `sd_IC`, `sd_CF` | Post-intervention standard deviations |
| `n_WM`, `n_IC`, `n_CF` | Outcome-specific sample sizes |

Empty fields represent unavailable outcome data. The dataset contains aggregate data only.

Intervention nodes: cognitively integrated exercise (CIE), multicomponent training (MCT), skill-based exercise (SBE), aerobic exercise (AE), and control conditions (CON).

## Analysis files

| File | Analysis |
| --- | --- |
| `MVNMA_20261130.Rmd` | Main MV-NMA, MCDA and secondary analyses |
| `UME_Analysis_DICfixed.R` | Unrelated mean effects (UME) model and inconsistency assessment |
| `M1_HN05_LKJ1.Rmd` | Half-normal (0.5) and LKJ (1) priors |
| `M2_HN10_LKJ1.Rmd` | Half-normal (1.0) and LKJ (1) priors |
| `M3_HN05_LKJ2.Rmd` | Half-normal (0.5) and LKJ (2) priors |
| `M4_HN10_LKJ2.Rmd` | Half-normal (1.0) and LKJ (2) priors |
| `PriorSensitivity_Compare.Rmd` | Comparison of reference and alternative prior models |
| `Age_MVNMA_metareg.R` | Age meta-regression |
| `NonCIE_LOSO_OneClick.R` | Full-model fit and 22 non-CIE study omission scenarios |
| `NonCIE_LOSO_Publication.R` | Tables and figures from non-CIE LOSO results |
| `DIC_raw_numeric_all_r_values_posthoc.csv` | DIC results for the three assumed within-study correlations |
| `Wishart_reference_from_Report7.csv` | Reference estimates from the original Wishart-prior model report |
| `SHA256SUMS.txt` | File checksums |

## Software and execution

The manuscript reports R version 4.4.1. Install R, JAGS 4.x, and the R packages specified in each script. Set the repository directory as the working directory in RStudio. Input paths are relative to this directory; analysis outputs are written to `outputs/`.

1. Run the main model and relevant analysis sections in `MVNMA_20261130.Rmd`.
2. Run `UME_Analysis_DICfixed.R` for the Bayesian inconsistency assessment.
3. Run the four alternative-prior R Markdown files, followed by `PriorSensitivity_Compare.Rmd`.
4. Run `NonCIE_LOSO_OneClick.R` for non-CIE LOSO analysis. `NonCIE_LOSO_Publication.R` uses the generated CSV files to produce tables and figures without refitting the models.

The meta-regression sections require study-level covariate inputs. The main R Markdown file requires its nine specified covariate columns; the age script requires `Age_covariate_review.csv` or an augmented dataset containing `cov_Age`. These covariate inputs, standalone CIE-study omission and three-study exclusion scripts, and the separate MCDA utility-difference calculation are not included in this repository. Their methods and results are reported in the manuscript and supplementary materials. The relevant scripts export software information and random seed records for new runs.

## Data provenance

`META.txt` retains the analysis dataset without numerical changes. For Sun 2024, the SBE and CON sample sizes for IC and WM are 11 and 15 in `META.txt`, respectively, and 16 and 18 in Supplementary Table S2a. For Liu 2025, the reaction-time means are recorded with positive signs in `META.txt`, whereas lower reaction times represent better performance. These discrepancies remain unresolved in the deposited data.
