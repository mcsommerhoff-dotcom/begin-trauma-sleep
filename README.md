# Childhood trauma, sleep-circadian irregularity and depressive symptoms in bipolar disorder

Analysis code for a 12-month prospective study of individuals with bipolar disorder
followed with continuous actigraphy and quarterly clinical assessments. The script
reproduces all analyses reported in the article and its supplementary material.

## Contents

| File | Description |
|---|---|
| `analysis_pipeline.R` | Complete analysis pipeline, from the input dataset to every table |

## Requirements

R 4.4.2 with the following packages (versions used in the original analyses):

| Package | Version |
|---|---|
| readxl | 1.4.5 |
| dplyr | 1.2.1 |
| tibble | 3.2.1 |
| lme4 | 1.1-35.5 |
| lmerTest | 3.2-1 |
| broom.mixed | 0.2.9.7 |
| performance | 0.15.3 |
| openxlsx | 4.2.8.1 |
| rmcorr | 0.7.0 |
| emmeans | 1.10.6 |
| pbkrtest | 0.5.3 |

```r
install.packages(c("readxl", "dplyr", "tibble", "lme4", "lmerTest", "broom.mixed",
                   "performance", "openxlsx", "rmcorr", "emmeans", "pbkrtest"))
```

## Input data

The script reads one Excel file (`dataset.xlsx`, sheet `data`) with one row per
participant and visit:

- `visit == "baseline"`: baseline sociodemographic and clinical data, including the
  Childhood Trauma Questionnaire subscales.
- `visit == "month_3"`, `"month_6"`, `"month_9"`, `"month_12"`: actigraphy summary of
  the quarter that ends at that visit (quarters with at least 14 valid nights) and the
  MADRS score rated at that visit.

Main variables: `ID`, `group`, `visit`, `study_day`, `age`, `female`, `hot_season`,
`relapse`, `madrs_sum`, `ctq_emotional_abuse`, `ctq_physical_abuse`, `ctq_sexual_abuse`,
`ctq_emotional_neglect`, `ctq_physical_neglect`, `TST_mean`, `TST_sd`, `CPD_min_mean`,
`TST_nobs`, `CPD_min_nobs`, `duration_illness`. The baseline tables use additional
clinical variables listed in the `continuous_vars` and `categorical_vars` vectors of the
script. A data dictionary of the variables used in the models is written to
`Data_replication.xlsx` when the script runs.

The participant-level data are not publicly available because they contain sensitive
clinical information.

## Usage

Place `dataset.xlsx` in the working directory and run the whole script:

```r
source("analysis_pipeline.R")
```

## Outputs

| Output | Content |
|---|---|
| `T1_baseline.xlsx`, `T1b_included_vs_excluded.xlsx` | Table 1 and comparison of included vs excluded participants |
| `T2_actigraphy_by_trauma.xlsx` | Table 2 |
| `M1_trauma_sleep.xlsx` | Table 3: childhood trauma and sleep-circadian measures |
| `M4_trauma_sleep_madrs.xlsx` | Table 4: sleep-circadian measures and depressive symptoms |
| `M5_holm_families.xlsx` | Holm-adjusted p values |
| `S1_*`, `S2_*` | Sensitivity analyses for Tables 3 and 4 |
| `S4_ctq_alternative_exposures.xlsx` | Alternative childhood trauma exposures |
| `S5_sens_common_sample.xlsx` | Main models in the common sample of quarters |
| `S6_sleep_madrs_nondecomposed.xlsx` | Models without between/within decomposition |
| `EMM_by_quarter.xlsx` | Estimated marginal means by quarter |
| `QC_*.xlsx`, `Desc_*.xlsx` | Data diagnostics, ICCs and additional descriptives |
| `sessionInfo_pipeline.txt` | R and package versions of the run |
