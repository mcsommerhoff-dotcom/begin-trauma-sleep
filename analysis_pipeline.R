# ============================================================
# Childhood trauma, sleep-circadian irregularity and depressive
# symptoms in bipolar disorder - analysis pipeline
# ============================================================
# Reproduces all analyses reported in the article and its
# supplementary material, from one input file.
#
# INPUT
#   DATA_FILE (sheet DATA_SHEET): one row per participant x visit.
#   Baseline rows (visit == "baseline") hold baseline clinical data;
#   follow-up rows (visit == "month_3", "month_6", "month_9",
#   "month_12") hold the actigraphy summary of the quarter that ends
#   at that visit (quarters with >= 14 valid nights) and the MADRS
#   rated at that visit. Variables are described in the data
#   dictionary written by the REPLICATION DATASET block.
#
# OUTPUT (written to the working directory)
#   QC_*.xlsx    data diagnostics
#   T1_*, T2_*   Tables 1 and 2
#   M1_*, M4_*   Tables 3 and 4; M5_* Holm-adjusted p values
#   S*_*.xlsx    sensitivity analyses
#   Desc_*.xlsx  additional descriptives
#   EMM_by_quarter.xlsx  estimated marginal means
#   sessionInfo_pipeline.txt
#
# USAGE
#   Place DATA_FILE in the working directory and run the whole
#   script from top to bottom.
# ============================================================

DATA_FILE  <- "dataset.xlsx"
DATA_SHEET <- "data"
MIN_VALID  <- 14   # minimum valid nights per quarter used to build the dataset

library(readxl)
library(dplyr)
library(tibble)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(performance)
library(openxlsx)
library(rmcorr)
library(emmeans)
library(pbkrtest)   # Kenward-Roger degrees of freedom for estimated marginal means

# ============================================================
# DATA PREPARATION
# ------------------------------------------------------------
# Derived variables shared by all analyses: restriction to participants
# with bipolar disorder, binary childhood trauma exposure from CTQ
# subscale cut-offs (at least moderate severity), alternative CTQ
# exposures, hot vs cold season, and log-transformed CPD.
# ============================================================

prepare_data_vars <- function(df, cpd_raw_var = "CPD_min_mean",
                               patient_group_value = "BD patients") {

  # ---- 0. Sanity checks (fail loudly instead of a cryptic dplyr error) ----
  required_ctq <- c("ctq_emotional_abuse", "ctq_physical_abuse", "ctq_sexual_abuse",
                     "ctq_emotional_neglect", "ctq_physical_neglect")
  missing_ctq <- setdiff(required_ctq, names(df))
  if (length(missing_ctq) > 0) {
    stop("prepare_data_vars(): missing CTQ subscale column(s): ",
         paste(missing_ctq, collapse = ", "))
  }
  if (!cpd_raw_var %in% names(df)) {
    candidates <- grep("CPD", names(df), value = TRUE, ignore.case = TRUE)
    stop("prepare_data_vars(): '", cpd_raw_var, "' not found in the dataset. ",
         "Columns containing 'CPD' that ARE present: ",
         paste(candidates, collapse = ", "),
         ". Pass the correct name, e.g. prepare_data_vars(df, cpd_raw_var = \"CPD_min_mean\").")
  }
  if (!"group" %in% names(df)) {
    stop("prepare_data_vars(): 'group' column not found - cannot exclude healthy controls.")
  }

  # ---- c) Exclude healthy controls - keep BD patients only ----
  n_before <- nrow(df)
  n_ids_before <- length(unique(df$ID))
  df <- df %>% filter(group == patient_group_value)
  n_after <- nrow(df)
  n_ids_after <- length(unique(df$ID))
  cat(sprintf(
    "prepare_data_vars(): excluded %d rows / %d participants not matching group == '%s' (kept %d rows / %d participants)\n",
    n_before - n_after, n_ids_before - n_ids_after, patient_group_value, n_after, n_ids_after
  ))

  # ---- relapse column compatibility shim ----
  if (!"relapse" %in% names(df) && "relapse_in_window" %in% names(df)) {
    df <- df %>% mutate(relapse = relapse_in_window)
    cat("prepare_data_vars(): 'relapse' column not found - aliased from 'relapse_in_window' (same 0/1 semantics).\n")
  } else if (!"relapse" %in% names(df)) {
    stop("prepare_data_vars(): neither 'relapse' nor 'relapse_in_window' found in the dataset - cannot proceed.")
  }

  # ---- a) CTQ subscale binarisation (>= moderate-trauma cutoff) ----
  df <- df %>%
    mutate(
      ctq_emotional_abuse   = as.numeric(ctq_emotional_abuse),
      ctq_physical_abuse    = as.numeric(ctq_physical_abuse),
      ctq_sexual_abuse      = as.numeric(ctq_sexual_abuse),
      ctq_emotional_neglect = as.numeric(ctq_emotional_neglect),
      ctq_physical_neglect  = as.numeric(ctq_physical_neglect),

      emotional_abuse_bin   = ctq_emotional_abuse   >= 13,
      physical_abuse_bin    = ctq_physical_abuse    >= 10,
      sexual_abuse_bin       = ctq_sexual_abuse      >= 8,
      emotional_neglect_bin = ctq_emotional_neglect >= 15,
      physical_neglect_bin  = ctq_physical_neglect  >= 10,
      any_ctq_bin = emotional_abuse_bin | physical_abuse_bin |
        sexual_abuse_bin | emotional_neglect_bin | physical_neglect_bin
    )

  df <- df %>%
    mutate(
      ctq_total = ctq_emotional_abuse + ctq_physical_abuse + ctq_sexual_abuse +
        ctq_emotional_neglect + ctq_physical_neglect,
      ctq_total_10 = ctq_total / 10,
      n_ctq_pos = as.numeric(emotional_abuse_bin) + as.numeric(physical_abuse_bin) +
        as.numeric(sexual_abuse_bin) + as.numeric(emotional_neglect_bin) +
        as.numeric(physical_neglect_bin),
      n_ctq_pos_cat = factor(
        case_when(n_ctq_pos == 0 ~ "0", n_ctq_pos == 1 ~ "1",
                  n_ctq_pos == 2 ~ "2", n_ctq_pos >= 3 ~ "3+"),
        levels = c("0", "1", "2", "3+")
      ),
      physical_sexual_abuse_bin = physical_abuse_bin | sexual_abuse_bin
    )

  df <- df %>%
    mutate(season = case_when(as.numeric(hot_season) == 1 ~ "Hot season",
                              as.numeric(hot_season) == 0 ~ "Cold season",
                              TRUE ~ NA_character_))

  # ---- b) log-transform CPD ----
  df <- df %>%
    mutate(log_CPD = log(.data[[cpd_raw_var]]))

  df
}

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>% prepare_data_vars()

# ============================================================
# DATA DIAGNOSTICS (A) - NORMALITY OF SLEEP OUTCOMES
# ------------------------------------------------------------
# Skewness, excess kurtosis and Shapiro-Wilk test of the raw sleep
# outcomes and of CPD before and after log-transformation.
# ============================================================

skewness_biased <- function(x) {
  x <- x[!is.na(x)]
  m <- mean(x)
  s <- sqrt(mean((x - m)^2))
  mean((x - m)^3) / s^3
}

kurtosis_excess_biased <- function(x) {
  x <- x[!is.na(x)]
  m <- mean(x)
  s <- sqrt(mean((x - m)^2))
  mean((x - m)^4) / s^4 - 3
}

normality_check <- function(varname, x) {
  x <- as.numeric(x)
  x <- x[!is.na(x)]
  sh <- if (length(x) >= 3 && length(x) <= 5000) {
    shapiro.test(x)
  } else {
    list(statistic = NA_real_, p.value = NA_real_)
  }
  tibble(
    variable = varname,
    n = length(x),
    skewness = skewness_biased(x),
    kurtosis_excess = kurtosis_excess_biased(x),
    shapiro_W = unname(sh$statistic),
    shapiro_p = sh$p.value
  )
}

normality_table <- bind_rows(
  normality_check("TST_mean (raw)", df$TST_mean),
  normality_check("TST_sd (raw)", df$TST_sd),
  normality_check("CPD_min_mean (raw, before log)", df$CPD_min_mean),
  normality_check("log_CPD (after log-transform)", df$log_CPD)
)

cat("\nNormality checks (raw outcome variables, BD-patient quarter-windows):\n")
print(normality_table)

wb_norm <- createWorkbook()
addWorksheet(wb_norm, "Normality_checks")
writeData(wb_norm, "Normality_checks", normality_table)
saveWorkbook(wb_norm, "QC_normality.xlsx", overwrite = TRUE)

cat("Excel exported successfully: QC_normality.xlsx\n")

# ============================================================
# DATA DIAGNOSTICS (B) - LINEARITY OF TIME
# ------------------------------------------------------------
# Linear vs linear + quadratic study time, compared with a
# likelihood-ratio test.
# ============================================================

time_linearity_outcomes <- c("TST_sd", "log_CPD")
linearity_results <- list()

for (tl_outcome in time_linearity_outcomes) {

  tl_model_vars <- c("ID", "study_day", tl_outcome, "any_ctq_bin",
                      "age", "female", "season", "relapse")

  df_lin <- df %>%
    select(all_of(tl_model_vars)) %>%
    na.omit() %>%
    mutate(
      ID = factor(ID),
      female = factor(female),
      study_day = as.numeric(study_day),
      study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
      age = as.numeric(age),
      season_hot = case_when(
        season == "Hot season" ~ "Hot",
        season == "Cold season" ~ "Cold",
        TRUE ~ NA_character_
      ),
      season_hot = factor(season_hot, levels = c("Cold", "Hot")),
      any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                           labels = c("No trauma", "Any trauma")),
      relapse = factor(relapse, levels = c(0, 1),
                               labels = c("No relapse", "Relapse")),
      outcome_value = as.numeric(.data[[tl_outcome]])
    ) %>%
    na.omit()

  model_linear <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + age + female + season_hot + relapse + (1 | ID),
    data = df_lin, REML = FALSE
  )

  model_quad <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + I(study_quarter_c^2) +
      age + female + season_hot + relapse + (1 | ID),
    data = df_lin, REML = FALSE
  )

  lrt <- anova(model_linear, model_quad)

  lrt_names <- colnames(lrt)
  chisq_col <- lrt_names[grepl("Chisq$", lrt_names)][1]
  pval_col  <- lrt_names[grepl("^Pr\\(", lrt_names)][1]

  quad_term <- tidy(model_quad, effects = "fixed", conf.int = TRUE) %>%
    filter(term == "I(study_quarter_c^2)")

  linearity_results[[tl_outcome]] <- tibble(
    outcome = tl_outcome,
    n_observations = nobs(model_linear),
    n_subjects = length(unique(df_lin$ID)),
    AIC_linear = AIC(model_linear),
    AIC_quadratic = AIC(model_quad),
    LRT_chisq = lrt[[chisq_col]][2],
    LRT_df = 1,
    LRT_p = lrt[[pval_col]][2],
    quad_beta = quad_term$estimate,
    quad_p = quad_term$p.value
  )
}

table_time_linearity <- bind_rows(linearity_results)

cat("\nLinearity-of-time check (linear vs. +quadratic study_quarter_c term):\n")
print(table_time_linearity)

wb_lin <- createWorkbook()
addWorksheet(wb_lin, "Time_linearity_check")
writeData(wb_lin, "Time_linearity_check", table_time_linearity)
saveWorkbook(wb_lin, "QC_time_linearity.xlsx", overwrite = TRUE)

cat("Excel exported successfully: QC_time_linearity.xlsx\n")

# ============================================================
# REPLICATION DATASET
# ------------------------------------------------------------
# Writes only the variables used in the analyses, with a data
# dictionary.
# ============================================================

replication_vars <- c(
  "ID", "study_day", "season", "relapse", "age", "female",
  "TST_mean", "TST_sd", "CPD_min_mean", "log_CPD", "madrs_sum",
  "ctq_emotional_abuse", "ctq_physical_abuse", "ctq_sexual_abuse",
  "ctq_emotional_neglect", "ctq_physical_neglect",
  "emotional_abuse_bin", "physical_abuse_bin", "sexual_abuse_bin",
  "emotional_neglect_bin", "physical_neglect_bin", "any_ctq_bin"
)

df_replication <- df %>% select(any_of(replication_vars))

data_dictionary <- tibble::tribble(
  ~variable,               ~description,
  "ID",                    "Participant identifier",
  "study_day",             "Time variable (days since baseline); rescaled to quarter-units (study_day/91.25) and centered as study_quarter_c inside each model",
  "season",                "Season of that window: Hot season (May-October) vs Cold season (November-April); entered as season_hot inside each model",
  "relapse",               "0/1, whether a mood-episode relapse occurred DURING this specific window (not lifetime)",
  "age",                   "Age in years (baseline)",
  "female",                "Sex, 0/1",
  "TST_mean",               "Mean total sleep time for the window (actigraphy)",
  "TST_sd",                 "SD of total sleep time for the window (actigraphy) - primary sleep variability outcome",
  "CPD_min_mean",           "Raw circadian phase-delay variable (minutes) for the window",
  "log_CPD",                "log(CPD_min_mean) - natural log, computed by prepare_data_vars()",
  "madrs_sum",              "MADRS depressive symptom total score for the window",
  "ctq_emotional_abuse",    "CTQ emotional abuse subscale score (raw)",
  "ctq_physical_abuse",     "CTQ physical abuse subscale score (raw)",
  "ctq_sexual_abuse",       "CTQ sexual abuse subscale score (raw)",
  "ctq_emotional_neglect",  "CTQ emotional neglect subscale score (raw)",
  "ctq_physical_neglect",   "CTQ physical neglect subscale score (raw)",
  "emotional_abuse_bin",    "TRUE if ctq_emotional_abuse >= 13 (at-least-moderate trauma cutoff)",
  "physical_abuse_bin",     "TRUE if ctq_physical_abuse >= 10",
  "sexual_abuse_bin",       "TRUE if ctq_sexual_abuse >= 8",
  "emotional_neglect_bin",  "TRUE if ctq_emotional_neglect >= 15",
  "physical_neglect_bin",   "TRUE if ctq_physical_neglect >= 10",
  "any_ctq_bin",            "TRUE if ANY of the 5 subscale cutoffs above is met (childhood trauma classification per manuscript methods)"
)

wb_replication <- createWorkbook()
addWorksheet(wb_replication, "Data")
writeData(wb_replication, "Data", df_replication)
addWorksheet(wb_replication, "Data dictionary")
writeData(wb_replication, "Data dictionary", data_dictionary)
saveWorkbook(wb_replication, "Data_replication.xlsx", overwrite = TRUE)

cat("Replication dataset exported:", nrow(df_replication), "rows x",
    ncol(df_replication), "columns -> Data_replication.xlsx\n")

# ============================================================
# TABLE 1 - BASELINE CHARACTERISTICS BY CHILDHOOD TRAUMA
# ------------------------------------------------------------
# Analytic sample: participants with baseline data, a trauma
# classification and at least one valid actigraphy quarter.
# Continuous variables: Mann-Whitney U test; categorical variables:
# chi-square test, or Fisher exact test when expected counts < 5.
# ============================================================

df_table1_raw <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>%
  prepare_data_vars() %>%
  mutate(sex = case_when(as.numeric(female) == 1 ~ "Female",
                         as.numeric(female) == 0 ~ "Male",
                         TRUE ~ NA_character_))

# Participants whose baseline record contains no clinical data
baseline_key_vars <- c("age", "female", "madrs_sum", "ymrs_sum", "hdrs_sum",
                       "duration_illness", "BMI")
excluded_no_baseline_ids <- df_table1_raw %>%
  filter(visit == "baseline") %>%
  filter(if_all(all_of(baseline_key_vars), is.na)) %>%
  pull(ID) %>%
  as.character()

# ---- Analytic-sample lookup: >=1 valid window for >=1 primary outcome ----
actigraphy_valid_ids <- df_table1_raw %>%
  filter(!is.na(TST_mean) | !is.na(TST_sd) | !is.na(CPD_min_mean)) %>%
  distinct(ID) %>%
  pull(ID) %>%
  as.character()

df_baseline <- df_table1_raw %>%
  filter(visit == "baseline") %>%
  filter(!as.character(ID) %in% excluded_no_baseline_ids) %>%
  filter(!is.na(any_ctq_bin)) %>%
  filter(as.character(ID) %in% actigraphy_valid_ids) %>%
  mutate(
    n_ctq_subscales_positive = emotional_abuse_bin + physical_abuse_bin +
      sexual_abuse_bin + emotional_neglect_bin + physical_neglect_bin,
    trauma_group = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                           labels = c("No trauma", "Any trauma")),
    smoker_current = case_when(
      smoking_current %in% c("Daily smoker", "Occasional smoker") ~ "Yes",
      smoking_current == "Non-smoker" ~ "No",
      TRUE ~ NA_character_
    ),
    alcohol_current_any = case_when(
      alcohol_current %in% c("Daily drinker", "Occasional drinker") ~ "Yes",
      alcohol_current == "No" ~ "No",
      TRUE ~ NA_character_
    )
  )

cat(sprintf(
  "Table 1 analytic sample: %d participants (baseline data available, allocated to a trauma group, and >=1 valid actigraphy window; excluded IDs with no baseline data: %s)\n",
  nrow(df_baseline), paste(excluded_no_baseline_ids, collapse = ", ")
))

continuous_vars <- c(
  "age",
  "BMI",
  "age_first_episode_onset",
  "age_first_diagnose",
  "age_first_hospitalization",
  "duration_illness",
  "medication_load",
  "ymrs_sum",
  "hdrs_sum",
  "madrs_sum",
  "hars_sum",
  "fast_sum",
  "ctq_sum",
  "n_ctq_subscales_positive"
)

categorical_vars <- c(
  "sex",
  "marital_status",
  "marital_status_binary",
  "education",
  "currently_working",
  "work_sick_leave_disability",
  "diagnosis_class",
  "predominant_polarity",
  "psych_symp",
  "psy_comorbidity_binary",
  "medical_comorbidity_binary",
  "family_history_affective_or_psychiatric",
  "suicide_yn",
  "mood_stabilizer",
  "lithium",
  "antidepressant",
  "antipsychotic",
  "benzodiazepine",
  "smoker_current",
  "alcohol_current_any",
  "substance_use"
)

summarize_continuous <- function(var, data) {
  x_all <- as.numeric(data[[var]])
  x0 <- x_all[data$trauma_group == "No trauma"]
  x1 <- x_all[data$trauma_group == "Any trauma"]
  x0 <- x0[!is.na(x0)]
  x1 <- x1[!is.na(x1)]
  x_all_valid <- x_all[!is.na(x_all)]

  test <- tryCatch(wilcox.test(x0, x1), error = function(e) NULL)
  stat_label <- if (!is.null(test)) sprintf("U = %.1f", unname(test$statistic)) else NA_character_
  p_val <- if (!is.null(test)) as.numeric(signif(test$p.value, 3)) else NA_real_

  tibble(
    variable = var,
    total = sprintf("%.2f (%.2f)", mean(x_all_valid), sd(x_all_valid)),
    no_trauma = sprintf("%.2f (%.2f)", mean(x0), sd(x0)),
    any_trauma = sprintf("%.2f (%.2f)", mean(x1), sd(x1)),
    statistic = stat_label,
    p_value = p_val
  )
}

summarize_categorical <- function(var, data) {
  x_full <- as.factor(as.character(data[[var]]))
  x_total <- droplevels(x_full[!is.na(x_full)])
  n_total <- length(x_total)

  grp_full <- data$trauma_group
  keep <- !is.na(x_full) & !is.na(grp_full)
  x <- droplevels(x_full[keep])
  grp <- droplevels(grp_full[keep])

  tab <- table(x, grp)

  test <- tryCatch({
    ct <- chisq.test(tab)
    if (all(ct$expected >= 5)) ct else fisher.test(tab)
  }, error = function(e) tryCatch(fisher.test(tab, simulate.p.value = TRUE),
                                   error = function(e2) NULL))

  if (is.null(test)) {
    stat_label <- NA_character_
    p_val <- NA_real_
  } else if (!is.null(test$statistic)) {
    stat_label <- sprintf("Chi2(%s) = %.2f", unname(test$parameter), unname(test$statistic))
    p_val <- as.numeric(signif(test$p.value, 3))
  } else {
    stat_label <- "Fisher exact"
    p_val <- as.numeric(signif(test$p.value, 3))
  }

  n_no    <- sum(grp == "No trauma")
  n_yes   <- sum(grp == "Any trauma")

  header_row <- tibble(
    variable = var, total = "", no_trauma = "", any_trauma = "",
    statistic = stat_label, p_value = p_val
  )

  level_rows <- bind_rows(lapply(levels(x_total), function(lv) {
    n_all_lv <- sum(x_total == lv)
    n_no_lv  <- sum(x == lv & grp == "No trauma")
    n_yes_lv <- sum(x == lv & grp == "Any trauma")
    tibble(
      variable = paste0("  ", lv),
      total = sprintf("%d (%.1f%%)", n_all_lv, 100 * n_all_lv / n_total),
      no_trauma = sprintf("%d (%.1f%%)", n_no_lv, 100 * n_no_lv / n_no),
      any_trauma = sprintf("%d (%.1f%%)", n_yes_lv, 100 * n_yes_lv / n_yes),
      statistic = NA_character_, p_value = NA_real_
    )
  }))

  bind_rows(header_row, level_rows)
}

table1_continuous <- bind_rows(lapply(continuous_vars, summarize_continuous, data = df_baseline))
table1_categorical <- bind_rows(lapply(categorical_vars, summarize_categorical, data = df_baseline))

n_total_sample <- nrow(df_baseline)
n_no_trauma    <- sum(df_baseline$trauma_group == "No trauma", na.rm = TRUE)
n_any_trauma   <- sum(df_baseline$trauma_group == "Any trauma", na.rm = TRUE)

sample_size_row <- tibble(
  variable = "N (participants)",
  total = as.character(n_total_sample),
  no_trauma = as.character(n_no_trauma),
  any_trauma = as.character(n_any_trauma),
  statistic = NA_character_, p_value = NA_real_
)

table1 <- bind_rows(
  sample_size_row,
  table1_continuous,
  table1_categorical
)

table1 <- table1 %>%
  mutate(
    p_value = ifelse(is.na(p_value), "",
                      ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))),
    statistic = ifelse(is.na(statistic), "", statistic)
  )

names(table1) <- c("Variable", "Total sample", "No trauma", "Any trauma", "Statistic", "p")

wb_t1 <- createWorkbook()
addWorksheet(wb_t1, "Table1_Baseline")
writeData(wb_t1, "Table1_Baseline", table1)
saveWorkbook(wb_t1, "T1_baseline.xlsx", overwrite = TRUE)

cat("Excel exported successfully: T1_baseline.xlsx\n")

# ============================================================
# TABLE 1b - INCLUDED VS EXCLUDED PARTICIPANTS
# ------------------------------------------------------------
# Same baseline variables as Table 1, comparing the analytic sample
# with the participants who were not included.
# ============================================================

df_baseline_111 <- df_table1_raw %>%
  filter(visit == "baseline") %>%
  filter(!as.character(ID) %in% excluded_no_baseline_ids) %>%
  mutate(
    n_ctq_subscales_positive = emotional_abuse_bin + physical_abuse_bin +
      sexual_abuse_bin + emotional_neglect_bin + physical_neglect_bin,
    smoker_current = case_when(
      smoking_current %in% c("Daily smoker", "Occasional smoker") ~ "Yes",
      smoking_current == "Non-smoker" ~ "No",
      TRUE ~ NA_character_
    ),
    alcohol_current_any = case_when(
      alcohol_current %in% c("Daily drinker", "Occasional drinker") ~ "Yes",
      alcohol_current == "No" ~ "No",
      TRUE ~ NA_character_
    ),
    inclusion_status = factor(
      as.character(ID) %in% as.character(df_baseline$ID),
      levels = c(FALSE, TRUE),
      labels = c("Excluded", "Included")
    )
  )

cat(sprintf(
  "Table 1b included-vs-excluded sample: %d participants (baseline BD cohort minus IDs with no baseline data) -> %d included / %d excluded\n",
  nrow(df_baseline_111),
  sum(df_baseline_111$inclusion_status == "Included"),
  sum(df_baseline_111$inclusion_status == "Excluded")
))

summarize_continuous_incl_excl <- function(var, data) {
  x_all <- as.numeric(data[[var]])
  x_excl <- x_all[data$inclusion_status == "Excluded"]
  x_incl <- x_all[data$inclusion_status == "Included"]
  x_excl <- x_excl[!is.na(x_excl)]
  x_incl <- x_incl[!is.na(x_incl)]
  x_all_valid <- x_all[!is.na(x_all)]

  test <- tryCatch(wilcox.test(x_excl, x_incl), error = function(e) NULL)
  stat_label <- if (!is.null(test)) sprintf("U = %.1f", unname(test$statistic)) else NA_character_
  p_val <- if (!is.null(test)) as.numeric(signif(test$p.value, 3)) else NA_real_

  tibble(
    variable = var,
    total = sprintf("%.2f (%.2f)", mean(x_all_valid), sd(x_all_valid)),
    excluded = sprintf("%.2f (%.2f)", mean(x_excl), sd(x_excl)),
    included = sprintf("%.2f (%.2f)", mean(x_incl), sd(x_incl)),
    statistic = stat_label,
    p_value = p_val
  )
}

summarize_categorical_incl_excl <- function(var, data) {
  x_full <- as.factor(as.character(data[[var]]))
  x_total <- droplevels(x_full[!is.na(x_full)])
  n_total <- length(x_total)

  grp_full <- data$inclusion_status
  keep <- !is.na(x_full) & !is.na(grp_full)
  x <- droplevels(x_full[keep])
  grp <- droplevels(grp_full[keep])

  tab <- table(x, grp)

  test <- tryCatch({
    ct <- chisq.test(tab)
    if (all(ct$expected >= 5)) ct else fisher.test(tab)
  }, error = function(e) tryCatch(fisher.test(tab, simulate.p.value = TRUE),
                                   error = function(e2) NULL))

  if (is.null(test)) {
    stat_label <- NA_character_
    p_val <- NA_real_
  } else if (!is.null(test$statistic)) {
    stat_label <- sprintf("Chi2(%s) = %.2f", unname(test$parameter), unname(test$statistic))
    p_val <- as.numeric(signif(test$p.value, 3))
  } else {
    stat_label <- "Fisher exact"
    p_val <- as.numeric(signif(test$p.value, 3))
  }

  n_excl <- sum(grp == "Excluded")
  n_incl <- sum(grp == "Included")

  header_row <- tibble(
    variable = var, total = "", excluded = "", included = "",
    statistic = stat_label, p_value = p_val
  )

  level_rows <- bind_rows(lapply(levels(x_total), function(lv) {
    n_all_lv  <- sum(x_total == lv)
    n_excl_lv <- sum(x == lv & grp == "Excluded")
    n_incl_lv <- sum(x == lv & grp == "Included")
    tibble(
      variable = paste0("  ", lv),
      total = sprintf("%d (%.1f%%)", n_all_lv, 100 * n_all_lv / n_total),
      excluded = sprintf("%d (%.1f%%)", n_excl_lv, 100 * n_excl_lv / n_excl),
      included = sprintf("%d (%.1f%%)", n_incl_lv, 100 * n_incl_lv / n_incl),
      statistic = NA_character_, p_value = NA_real_
    )
  }))

  bind_rows(header_row, level_rows)
}

table1b_continuous  <- bind_rows(lapply(continuous_vars, summarize_continuous_incl_excl, data = df_baseline_111))
table1b_categorical <- bind_rows(lapply(categorical_vars, summarize_categorical_incl_excl, data = df_baseline_111))

n_total_111   <- nrow(df_baseline_111)
n_excluded_35 <- sum(df_baseline_111$inclusion_status == "Excluded")
n_included_76 <- sum(df_baseline_111$inclusion_status == "Included")

sample_size_row_1b <- tibble(
  variable = "N (participants)",
  total = as.character(n_total_111),
  excluded = as.character(n_excluded_35),
  included = as.character(n_included_76),
  statistic = NA_character_, p_value = NA_real_
)

df_baseline_111_relapse <- df_baseline_111 %>%
  mutate(
    n_relapse_events = as.numeric(n_relapse_events),
    ever_relapsed    = as.numeric(ever_relapsed)
  )
table1b_relapse <- bind_rows(
  summarize_continuous_incl_excl("n_relapse_events", df_baseline_111_relapse),
  summarize_categorical_incl_excl("ever_relapsed", df_baseline_111_relapse)
)

table1b <- bind_rows(
  sample_size_row_1b,
  table1b_continuous,
  table1b_relapse,
  table1b_categorical
)

table1b <- table1b %>%
  mutate(
    p_value = ifelse(is.na(p_value), "",
                      ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))),
    statistic = ifelse(is.na(statistic), "", statistic)
  )

names(table1b) <- c("Variable",
                    sprintf("Total sample (n=%d)", n_total_111),
                    sprintf("Excluded (n=%d)", n_excluded_35),
                    sprintf("Included (n=%d)", n_included_76),
                    "Statistic", "p")

wb_t1b <- createWorkbook()
addWorksheet(wb_t1b, "Table1b_Included_vs_Excluded")
writeData(wb_t1b, "Table1b_Included_vs_Excluded", table1b)
saveWorkbook(wb_t1b, "T1b_included_vs_excluded.xlsx", overwrite = TRUE)

cat("Excel exported successfully: T1b_included_vs_excluded.xlsx\n")

# ============================================================
# DATA DIAGNOSTICS (C) - DISTRIBUTION OF BASELINE CONTINUOUS VARIABLES
# ------------------------------------------------------------
# Normality checks by comparison group for Tables 1 and 1b.
# ============================================================

baseline_distribution_check <- function(data, group_var, vars, comparison_label) {
  bind_rows(lapply(vars, function(v) {
    bind_rows(lapply(levels(droplevels(factor(data[[group_var]]))), function(g) {
      x <- as.numeric(data[[v]][data[[group_var]] == g])
      x <- x[!is.na(x)]
      if (length(x) < 3) {
        return(tibble(comparison = comparison_label, variable = v, group = g,
                      n = length(x), mean_sd = NA_character_, median_iqr = NA_character_,
                      skewness = NA_real_, kurtosis_excess = NA_real_,
                      shapiro_W = NA_real_, shapiro_p = NA_real_))
      }
      q <- quantile(x, c(.25, .5, .75))
      if (length(unique(x)) < 2) {
        return(tibble(comparison = comparison_label, variable = v, group = g,
                      n = length(x),
                      mean_sd = sprintf("%.2f (%.2f)", mean(x), sd(x)),
                      median_iqr = sprintf("%.2f [%.2f-%.2f]", q[2], q[1], q[3]),
                      skewness = NA_real_, kurtosis_excess = NA_real_,
                      shapiro_W = NA_real_, shapiro_p = NA_real_))
      }
      normality_check(v, x) %>%
        transmute(comparison = comparison_label, variable, group = g, n,
                  mean_sd = sprintf("%.2f (%.2f)", mean(x), sd(x)),
                  median_iqr = sprintf("%.2f [%.2f-%.2f]", q[2], q[1], q[3]),
                  skewness, kurtosis_excess, shapiro_W, shapiro_p)
    }))
  }))
}

baseline_normality <- bind_rows(
  baseline_distribution_check(df_baseline, "trauma_group", continuous_vars,
                              "Table 1: No trauma vs Any trauma"),
  baseline_distribution_check(df_baseline_111, "inclusion_status", continuous_vars,
                              "Table 1b: Included vs Excluded")
) %>%
  mutate(across(c(skewness, kurtosis_excess, shapiro_W), ~ round(.x, 3)),
         shapiro_p = signif(shapiro_p, 3),
         non_normal_flag = (!is.na(shapiro_p) & shapiro_p < .05) |
           (!is.na(skewness) & abs(skewness) > 1))

baseline_normality_summary <- baseline_normality %>%
  group_by(comparison, variable) %>%
  summarise(any_group_non_normal = any(non_normal_flag, na.rm = TRUE),
            min_n_group = min(n), .groups = "drop")

cat("\nBaseline continuous variables - distribution by comparison group:\n")
print(baseline_normality_summary, n = Inf)

wb_norm_bl <- createWorkbook()
addWorksheet(wb_norm_bl, "By group")
writeData(wb_norm_bl, "By group", baseline_normality)
addWorksheet(wb_norm_bl, "Summary")
writeData(wb_norm_bl, "Summary", baseline_normality_summary)
saveWorkbook(wb_norm_bl, "QC_normality_baseline.xlsx", overwrite = TRUE)

cat("Excel exported successfully: QC_normality_baseline.xlsx\n")

# ============================================================
# CTQ SUBSCALE DESCRIPTIVES (analytic sample)
# ============================================================

summarize_ctq_subscale <- function(var, data) {
  x_all <- as.numeric(data[[var]])
  x0 <- x_all[data$trauma_group == "No trauma"]
  x1 <- x_all[data$trauma_group == "Any trauma"]
  x0 <- x0[!is.na(x0)]
  x1 <- x1[!is.na(x1)]
  x_all_valid <- x_all[!is.na(x_all)]

  test <- tryCatch(wilcox.test(x0, x1), error = function(e) NULL)
  stat_label <- if (!is.null(test)) sprintf("U = %.1f", unname(test$statistic)) else NA_character_
  p_val <- if (!is.null(test)) as.numeric(signif(test$p.value, 3)) else NA_real_

  tibble(
    variable = var,
    n_total = length(x_all_valid),
    total = sprintf("%.2f (%.2f)", mean(x_all_valid), sd(x_all_valid)),
    n_no_trauma = length(x0),
    no_trauma = sprintf("%.2f (%.2f)", mean(x0), sd(x0)),
    n_any_trauma = length(x1),
    any_trauma = sprintf("%.2f (%.2f)", mean(x1), sd(x1)),
    statistic = stat_label,
    p_value = p_val
  )
}

# ---- n (%) of participants classified "positive" on each subscale ----
ctq_subscale_bin_map <- c(
  ctq_emotional_abuse   = "emotional_abuse_bin",
  ctq_physical_abuse    = "physical_abuse_bin",
  ctq_sexual_abuse      = "sexual_abuse_bin",
  ctq_emotional_neglect = "emotional_neglect_bin",
  ctq_physical_neglect  = "physical_neglect_bin"
)

summarize_ctq_subscale_positive <- function(var, bin_var, data) {
  b_all <- as.logical(data[[bin_var]])
  b0 <- b_all[data$trauma_group == "No trauma"]
  b1 <- b_all[data$trauma_group == "Any trauma"]
  b_all <- b_all[!is.na(b_all)]
  b0 <- b0[!is.na(b0)]
  b1 <- b1[!is.na(b1)]

  tibble(
    variable = var,
    positive_total = sprintf("%d (%.1f%%)", sum(b_all), 100 * mean(b_all)),
    positive_no_trauma = sprintf("%d (%.1f%%)", sum(b0), 100 * mean(b0)),
    positive_any_trauma = sprintf("%d (%.1f%%)", sum(b1), 100 * mean(b1))
  )
}

table_ctq_subscales_positive <- bind_rows(lapply(
  names(ctq_subscale_bin_map),
  function(v) summarize_ctq_subscale_positive(v, ctq_subscale_bin_map[[v]], df_baseline)
))

ctq_subscale_vars <- c(
  "ctq_emotional_abuse", "ctq_physical_abuse", "ctq_sexual_abuse",
  "ctq_emotional_neglect", "ctq_physical_neglect", "ctq_sum"
)

table_ctq_subscales <- bind_rows(
  lapply(ctq_subscale_vars, summarize_ctq_subscale, data = df_baseline)
) %>%
  left_join(table_ctq_subscales_positive, by = "variable") %>%
  mutate(
    across(c(positive_total, positive_no_trauma, positive_any_trauma),
           ~ ifelse(is.na(.x), "—", .x)),
    p_value_display = ifelse(is.na(p_value), "",
                              ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))),
    variable = recode(variable,
                       ctq_emotional_abuse   = "Emotional abuse",
                       ctq_physical_abuse    = "Physical abuse",
                       ctq_sexual_abuse      = "Sexual abuse",
                       ctq_emotional_neglect = "Emotional neglect",
                       ctq_physical_neglect  = "Physical neglect",
                       ctq_sum               = "CTQ total score")
  ) %>%
  relocate(positive_total, .after = total) %>%
  relocate(positive_no_trauma, .after = no_trauma) %>%
  relocate(positive_any_trauma, .after = any_trauma)

print(table_ctq_subscales)

wb_ctqsub <- createWorkbook()
addWorksheet(wb_ctqsub, "CTQ_subscale_descriptives")
writeData(wb_ctqsub, "CTQ_subscale_descriptives", table_ctq_subscales)
saveWorkbook(wb_ctqsub, "Desc_CTQ_subscales.xlsx", overwrite = TRUE)

cat("Excel exported successfully: Desc_CTQ_subscales.xlsx\n")

# ============================================================
# ACTIGRAPHY SAMPLE SUMMARY
# ------------------------------------------------------------
# Per-participant averages across quarters, then sample mean (SD).
# ============================================================

safe_mean <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

actigraphy_participant_summary <- df %>%
  group_by(ID) %>%
  summarise(
    TST_mean_participant     = safe_mean(TST_mean),
    TST_sd_participant       = safe_mean(TST_sd),
    CPD_min_mean_participant = safe_mean(CPD_min_mean),
    SE_mean_participant      = safe_mean(SE_mean),
    n_quarter_windows        = n(),
    .groups = "drop"
  )

actigraphy_sample_stats <- tibble(
  variable = c("TST (min)", "TST variability / SD (min)", "CPD (min)", "Sleep efficiency, SE (%)"),
  n_participants = c(
    sum(!is.na(actigraphy_participant_summary$TST_mean_participant)),
    sum(!is.na(actigraphy_participant_summary$TST_sd_participant)),
    sum(!is.na(actigraphy_participant_summary$CPD_min_mean_participant)),
    sum(!is.na(actigraphy_participant_summary$SE_mean_participant))
  ),
  mean = c(
    mean(actigraphy_participant_summary$TST_mean_participant, na.rm = TRUE),
    mean(actigraphy_participant_summary$TST_sd_participant, na.rm = TRUE),
    mean(actigraphy_participant_summary$CPD_min_mean_participant, na.rm = TRUE),
    mean(actigraphy_participant_summary$SE_mean_participant, na.rm = TRUE)
  ),
  sd = c(
    sd(actigraphy_participant_summary$TST_mean_participant, na.rm = TRUE),
    sd(actigraphy_participant_summary$TST_sd_participant, na.rm = TRUE),
    sd(actigraphy_participant_summary$CPD_min_mean_participant, na.rm = TRUE),
    sd(actigraphy_participant_summary$SE_mean_participant, na.rm = TRUE)
  )
)

cat("\nActigraphy sample summary (participant-level averages across quarter-windows):\n")
for (i in seq_len(nrow(actigraphy_sample_stats))) {
  cat(sprintf("  %s: mean = %.2f, SD = %.2f (n = %d)\n",
              actigraphy_sample_stats$variable[i],
              actigraphy_sample_stats$mean[i],
              actigraphy_sample_stats$sd[i],
              actigraphy_sample_stats$n_participants[i]))
}

wb_actig <- createWorkbook()
addWorksheet(wb_actig, "Per_participant_averages")
writeData(wb_actig, "Per_participant_averages", actigraphy_participant_summary)
addWorksheet(wb_actig, "Sample_summary_stats")
writeData(wb_actig, "Sample_summary_stats", actigraphy_sample_stats)
saveWorkbook(wb_actig, "Desc_actigraphy_participant.xlsx", overwrite = TRUE)

cat("Excel exported successfully: Desc_actigraphy_participant.xlsx\n")

# ============================================================
# TABLE 2 - ACTIGRAPHY DESCRIPTIVES BY CHILDHOOD TRAUMA
# ============================================================

df_trauma_lookup <- df %>%
  group_by(ID) %>%
  summarise(any_ctq_bin = dplyr::first(any_ctq_bin), .groups = "drop") %>%
  mutate(trauma_group = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                                labels = c("No trauma", "Any trauma")))

actigraphy_by_trauma <- actigraphy_participant_summary %>%
  left_join(df_trauma_lookup, by = "ID") %>%
  filter(!is.na(trauma_group)) %>%
  filter(as.character(ID) %in% actigraphy_valid_ids)

cat(sprintf(
  "Table 2 analytic sample: %d participants (allocated to a trauma group and >=1 valid actigraphy window): %d no trauma, %d any trauma\n",
  nrow(actigraphy_by_trauma),
  sum(actigraphy_by_trauma$trauma_group == "No trauma"),
  sum(actigraphy_by_trauma$trauma_group == "Any trauma")
))

summarize_actigraphy_var <- function(var, data) {
  x_all <- data[[var]]
  x0 <- x_all[data$trauma_group == "No trauma"]
  x1 <- x_all[data$trauma_group == "Any trauma"]
  x0 <- x0[!is.na(x0)]
  x1 <- x1[!is.na(x1)]
  x_all_valid <- x_all[!is.na(x_all)]

  test <- tryCatch(wilcox.test(x0, x1), error = function(e) NULL)
  stat_label <- if (!is.null(test)) sprintf("U = %.1f", unname(test$statistic)) else NA_character_
  p_val <- if (!is.null(test)) as.numeric(signif(test$p.value, 3)) else NA_real_

  tibble(
    variable = var,
    n_total = length(x_all_valid),
    total = sprintf("%.2f (%.2f)", mean(x_all_valid), sd(x_all_valid)),
    n_no_trauma = length(x0),
    no_trauma = sprintf("%.2f (%.2f)", mean(x0), sd(x0)),
    n_any_trauma = length(x1),
    any_trauma = sprintf("%.2f (%.2f)", mean(x1), sd(x1)),
    statistic = stat_label,
    p_value = p_val
  )
}

actigraphy_vars <- c("TST_mean_participant", "TST_sd_participant",
                      "CPD_min_mean_participant", "SE_mean_participant")

table2_actigraphy <- bind_rows(lapply(actigraphy_vars, summarize_actigraphy_var, data = actigraphy_by_trauma)) %>%
  mutate(
    p_value_display = ifelse(is.na(p_value), "",
                              ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))),
    variable = recode(variable,
                       TST_mean_participant = "TST (min)",
                       TST_sd_participant = "TST variability / SD (min)",
                       CPD_min_mean_participant = "CPD (min)",
                       SE_mean_participant = "Sleep efficiency, SE (%)")
  )

print(table2_actigraphy)

wb_t2actig <- createWorkbook()
addWorksheet(wb_t2actig, "Table2_Actigraphy_by_CTQ")
writeData(wb_t2actig, "Table2_Actigraphy_by_CTQ", table2_actigraphy)
saveWorkbook(wb_t2actig, "T2_actigraphy_by_trauma.xlsx", overwrite = TRUE)

cat("Excel exported successfully: T2_actigraphy_by_trauma.xlsx\n")

# ============================================================
# CORRELATION BETWEEN TST VARIABILITY AND log-CPD
# ------------------------------------------------------------
# Pooled, between-person (person means) and within-person
# (repeated-measures correlation) associations, and ICCs.
# ============================================================

df_corr_sleep <- df %>%
  filter(visit != "baseline") %>%
  filter(!is.na(any_ctq_bin)) %>%
  filter(as.character(ID) %in% actigraphy_valid_ids) %>%
  select(ID, study_day, TST_sd, log_CPD) %>%
  mutate(TST_sd = as.numeric(TST_sd), log_CPD = as.numeric(log_CPD)) %>%
  filter(is.finite(TST_sd), is.finite(log_CPD)) %>%
  mutate(ID = factor(ID))

n_corr_windows <- nrow(df_corr_sleep)
n_corr_ids     <- n_distinct(df_corr_sleep$ID)
n_corr_ids_rm  <- sum(table(droplevels(df_corr_sleep$ID)) >= 2)

# ---- 1. Pooled ----
corr_pooled <- cor.test(df_corr_sleep$TST_sd, df_corr_sleep$log_CPD, method = "pearson")

# ---- 2. Between-person (person means) ----
corr_person_means <- df_corr_sleep %>%
  group_by(ID) %>%
  summarise(TST_sd_pm = mean(TST_sd), log_CPD_pm = mean(log_CPD), .groups = "drop")

corr_between <- cor.test(corr_person_means$TST_sd_pm, corr_person_means$log_CPD_pm,
                         method = "pearson")

# ---- 3. Within-person (repeated-measures correlation) ----
corr_within <- rmcorr(participant = ID, measure1 = TST_sd, measure2 = log_CPD,
                      dataset = as.data.frame(df_corr_sleep))

# ---- 4. ICC of each measure in this sample ----
icc_corr <- function(d, var) {
  d$.y <- d[[var]]
  performance::icc(lmer(.y ~ 1 + (1 | ID), data = d, REML = TRUE))$ICC_adjusted
}

corr_sleep_table <- tibble(
  level   = c("Pooled (all windows)",
              "Between-person (person means)",
              "Within-person (rmcorr)"),
  r       = c(unname(corr_pooled$estimate), unname(corr_between$estimate), corr_within$r),
  ci_low  = c(corr_pooled$conf.int[1], corr_between$conf.int[1], corr_within$CI[1]),
  ci_high = c(corr_pooled$conf.int[2], corr_between$conf.int[2], corr_within$CI[2]),
  df      = c(unname(corr_pooled$parameter), unname(corr_between$parameter), corr_within$df),
  p_value = c(corr_pooled$p.value, corr_between$p.value, corr_within$p),
  n       = c(sprintf("%d windows / %d participants", n_corr_windows, n_corr_ids),
              sprintf("%d participants", nrow(corr_person_means)),
              sprintf("%d windows / %d participants with >= 2 windows",
                      sum(df_corr_sleep$ID %in% names(which(table(droplevels(df_corr_sleep$ID)) >= 2))),
                      n_corr_ids_rm))
) %>%
  mutate(across(c(r, ci_low, ci_high), ~ round(.x, 3)))

corr_sleep_icc <- tibble(
  measure = c("TST_sd", "log_CPD"),
  ICC_unconditional = round(c(icc_corr(df_corr_sleep, "TST_sd"),
                              icc_corr(df_corr_sleep, "log_CPD")), 3)
)

cat("\nCorrelation TST_sd - log_CPD (between- and within-person):\n")
print(corr_sleep_table)
print(corr_sleep_icc)

wb_corr <- createWorkbook()
addWorksheet(wb_corr, "Correlations")
writeData(wb_corr, "Correlations", corr_sleep_table)
addWorksheet(wb_corr, "ICC")
writeData(wb_corr, "ICC", corr_sleep_icc)
saveWorkbook(wb_corr, "Desc_corr_TSTsd_logCPD.xlsx", overwrite = TRUE)

cat("Excel exported successfully: Desc_corr_TSTsd_logCPD.xlsx\n")

# ============================================================
# ANALYSES 1 - CHILDHOOD TRAUMA AND SLEEP-CIRCADIAN MEASURES (Table 3)
# ------------------------------------------------------------
# Linear mixed-effects models with a random intercept per participant.
# Outcomes: log-CPD (primary) and TST variability (secondary).
# Model 0: study time + age + sex + hot season + quarter relapse.
# Model 1: Model 0 + any childhood trauma. Study time is days since
# baseline rescaled to quarters (/91.25) and centred.
# ============================================================

outcomes <- c("TST_sd", "log_CPD")

ctq_var <- "any_ctq_bin"

all_model_comparisons <- list()
all_fixed_effects     <- list()
all_fixed_effects_crude <- list()
all_fit_indices       <- list()
all_dataset_info      <- list()
all_df_model_ids      <- list()

for (outcome in outcomes) {

  cat("\n============================================\n")
  cat("Running any_ctq_bin models for outcome:", outcome, "\n")
  cat("============================================\n")

  model_vars <- c(
    "ID",
    "study_day",
    outcome,
    ctq_var,
    "age",
    "female",
    "season",
    "relapse"
  )

  # ---- Prepare dataset ----
  df_model <- df %>%
    select(all_of(model_vars)) %>%
    na.omit() %>%
    mutate(
      ID = factor(ID),
      female = factor(female),
      study_day = as.numeric(study_day),
      study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
      age = as.numeric(age),

      season_hot = case_when(
        season == "Hot season" ~ "Hot",
        season == "Cold season" ~ "Cold",
        TRUE ~ NA_character_
      ),
      season_hot = factor(
        season_hot,
        levels = c("Cold", "Hot")
      ),

      any_ctq_bin = factor(
        any_ctq_bin,
        levels = c(FALSE, TRUE),
        labels = c("No trauma", "Any trauma")
      ),
      relapse = factor(
        relapse,
        levels = c(0, 1),
        labels = c("No relapse", "Relapse")
      ),

      outcome_value = as.numeric(.data[[outcome]])
    ) %>%
    na.omit()

  # ---- Hierarchical mixed models ----
  model0 <- lmer(
    outcome_value ~ study_quarter_c + age + female + season_hot + relapse + (1 | ID),
    data = df_model, REML = FALSE
  )

  model1 <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + age + female + season_hot + relapse + (1 | ID),
    data = df_model, REML = FALSE
  )

  # ---- Model comparison ----
  model_comparison <- anova(model0, model1)
  model_comparison_df <- as.data.frame(model_comparison) %>%
    mutate(outcome = outcome, model_term = rownames(model_comparison))
  all_model_comparisons[[outcome]] <- model_comparison_df

  results_model0 <- tidy(model0, effects = "fixed", conf.int = TRUE) %>%
    mutate(model = "Model 0: study_quarter_c + age + female + hot season + relapse")

  results_model1 <- tidy(model1, effects = "fixed", conf.int = TRUE) %>%
    mutate(model = "Model 1: + any_ctq_bin")

  fixed_effects <- bind_rows(results_model0, results_model1) %>%
    mutate(outcome = outcome) %>%
    select(outcome, model, term, estimate, std.error, statistic, df,
           p.value, conf.low, conf.high)

  all_fixed_effects[[outcome]] <- fixed_effects

  # ---- Crude / unadjusted models (no covariates) ----
  model1_crude <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + (1 | ID),
    data = df_model, REML = FALSE
  )

  results_model1_crude <- tidy(model1_crude, effects = "fixed", conf.int = TRUE) %>%
    mutate(model = "Crude Model 1: any_ctq_bin only (unadjusted)")

  fixed_effects_crude <- results_model1_crude %>%
    mutate(outcome = outcome) %>%
    select(outcome, model, term, estimate, std.error, statistic, df,
           p.value, conf.low, conf.high)

  all_fixed_effects_crude[[outcome]] <- fixed_effects_crude

  # ---- Fit indices ----
  r2_model0 <- r2(model0)
  r2_model1 <- r2(model1)

  fit_indices <- data.frame(
    outcome = outcome,
    model = c(
      "Model 0: study_quarter_c + age + female + hot season + relapse",
      "Model 1: + any_ctq_bin"
    ),
    AIC = c(AIC(model0), AIC(model1)),
    BIC = c(BIC(model0), BIC(model1)),
    logLik = c(as.numeric(logLik(model0)), as.numeric(logLik(model1))),
    n_observations = c(nobs(model0), nobs(model1)),
    R2_marginal = c(r2_model0$R2_marginal, r2_model1$R2_marginal),
    R2_conditional = c(r2_model0$R2_conditional, r2_model1$R2_conditional)
  )

  all_fit_indices[[outcome]] <- fit_indices

  # ---- Dataset info ----
  dataset_info <- data.frame(
    outcome = outcome,
    ctq_variable = ctq_var,
    season_variable = "Hot (May-Oct) vs cold season",
    n_observations = nrow(df_model),
    n_subjects = length(unique(df_model$ID)),
    n_hot_season = sum(df_model$season_hot == "Hot"),
    n_cold_season = sum(df_model$season_hot == "Cold")
  )

  all_dataset_info[[outcome]] <- dataset_info

  all_df_model_ids[[outcome]] <- df_model %>%
    select(ID, study_day, relapse)
}

model_comparisons_all <- bind_rows(all_model_comparisons)
fixed_effects_all     <- bind_rows(all_fixed_effects)
fixed_effects_crude_all <- bind_rows(all_fixed_effects_crude)
fit_indices_all        <- bind_rows(all_fit_indices)
dataset_info_all       <- bind_rows(all_dataset_info)

output_file <- "M1_trauma_sleep.xlsx"

wb <- createWorkbook()

addWorksheet(wb, "Model comparison")
writeData(wb, "Model comparison", model_comparisons_all)

addWorksheet(wb, "Fixed effects")
writeData(wb, "Fixed effects", fixed_effects_all)

addWorksheet(wb, "Fixed effects crude")
writeData(wb, "Fixed effects crude", fixed_effects_crude_all)

addWorksheet(wb, "Fit indices")
writeData(wb, "Fit indices", fit_indices_all)

addWorksheet(wb, "Dataset info")
writeData(wb, "Dataset info", dataset_info_all)

saveWorkbook(wb, output_file, overwrite = TRUE)

cat("Excel exported successfully:", output_file, "\n")

# ============================================================
# OBSERVATIONS PER QUARTER
# ------------------------------------------------------------
# Valid actigraphy quarters, participants and relapses per study
# quarter and trauma group for the samples of Tables 3 and 4.
# ============================================================

event_to_quarter <- c(
  "month_3"  = 1,
  "month_6"  = 2,
  "month_9"  = 3,
  "month_12" = 4
)

event_lookup <- df %>%
  select(ID, study_day, visit) %>%
  distinct(ID, study_day, .keep_all = TRUE)

any_ctq_lookup <- df %>% distinct(ID, any_ctq_bin)

# ---- (i) Observations per quarter, by outcome and trauma group ----
all_obs_per_quarter <- list()
for (outcome in outcomes) {
  ids_df <- all_df_model_ids[[outcome]] %>%
    left_join(any_ctq_lookup, by = "ID") %>%
    left_join(event_lookup, by = c("ID", "study_day")) %>%
    mutate(quarter = unname(event_to_quarter[visit]))

  obs_q <- ids_df %>%
    filter(!is.na(quarter)) %>%
    group_by(quarter, any_ctq_bin) %>%
    summarise(
      n_observations = n(),
      n_participants = n_distinct(ID),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome) %>%
    select(outcome, quarter, any_ctq_bin, n_observations, n_participants)

  all_obs_per_quarter[[outcome]] <- obs_q
}
obs_per_quarter <- bind_rows(all_obs_per_quarter) %>%
  arrange(outcome, quarter, any_ctq_bin)

# ---- (ii) Relapse events - window level, within modeled windows ----
relapse_lookup <- df %>%
  select(ID, study_day, relapse_n_in_window) %>%
  distinct(ID, study_day, .keep_all = TRUE) %>%
  mutate(relapse_n_in_window = as.numeric(relapse_n_in_window))

all_relapse_windows <- list()
for (outcome in outcomes) {
  ids_df <- all_df_model_ids[[outcome]] %>%
    left_join(any_ctq_lookup, by = "ID") %>%
    left_join(relapse_lookup, by = c("ID", "study_day")) %>%
    left_join(event_lookup, by = c("ID", "study_day")) %>%
    mutate(quarter = unname(event_to_quarter[visit])) %>%
    filter(!is.na(quarter))

  relapse_q <- ids_df %>%
    group_by(quarter, any_ctq_bin) %>%
    summarise(
      n_windows_with_relapse = sum(relapse == "Relapse", na.rm = TRUE),
      n_episodes_in_windows  = sum(relapse_n_in_window, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(outcome = outcome) %>%
    select(outcome, quarter, any_ctq_bin, n_windows_with_relapse, n_episodes_in_windows)

  all_relapse_windows[[outcome]] <- relapse_q
}
relapse_windows_summary <- bind_rows(all_relapse_windows) %>%
  arrange(outcome, quarter, any_ctq_bin)

# ---- (iii) Relapse events - whole follow-up, participant level ----
relapse_participant_summary <- df_baseline %>%
  distinct(ID, any_ctq_bin, ever_relapsed, n_relapse_events) %>%
  mutate(
    ever_relapsed    = as.numeric(ever_relapsed),
    n_relapse_events = as.numeric(n_relapse_events)
  ) %>%
  group_by(any_ctq_bin) %>%
  summarise(
    n_participants               = n(),
    n_participants_with_relapse  = sum(ever_relapsed == 1, na.rm = TRUE),
    n_relapse_episodes_total     = sum(n_relapse_events, na.rm = TRUE),
    .groups = "drop"
  )

# ---- (iv) Relapse - formal comparison between trauma groups ----
df_baseline_relapse <- df_baseline %>%
  mutate(
    ever_relapsed    = as.numeric(ever_relapsed),
    n_relapse_events = as.numeric(n_relapse_events)
  )

relapse_group_comparison <- bind_rows(
  summarize_categorical("ever_relapsed", df_baseline_relapse),
  summarize_continuous("n_relapse_events", df_baseline_relapse)
)

# ---- Export ----
wb_desc <- createWorkbook()

addWorksheet(wb_desc, "Obs per quarter")
writeData(wb_desc, "Obs per quarter", obs_per_quarter)

addWorksheet(wb_desc, "Relapse in modeled windows")
writeData(wb_desc, "Relapse in modeled windows", relapse_windows_summary)

addWorksheet(wb_desc, "Relapse whole follow-up")
writeData(wb_desc, "Relapse whole follow-up", relapse_participant_summary)

addWorksheet(wb_desc, "Relapse group comparison")
writeData(wb_desc, "Relapse group comparison", relapse_group_comparison)

saveWorkbook(wb_desc, "Desc_obs_per_quarter.xlsx", overwrite = TRUE)

cat("Excel exported successfully: Desc_obs_per_quarter.xlsx\n")

# ============================================================
# HELPERS SHARED BY ANALYSES 3, 4b, 7, 8 AND 10
# ============================================================

prep_lmm_df <- function(df, vars) {
  df %>%
    select(all_of(unique(c("ID", "study_day", "age", "female",
                           "season", "relapse", vars)))) %>%
    na.omit() %>%
    mutate(
      ID = factor(ID),
      female = factor(female),
      study_day = as.numeric(study_day),
      study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
      age = as.numeric(age),
      season_hot = factor(
        case_when(
          season == "Hot season" ~ "Hot",
          season == "Cold season" ~ "Cold",
          TRUE ~ NA_character_
        ),
        levels = c("Cold", "Hot")
      ),
      relapse = factor(relapse, levels = c(0, 1),
                       labels = c("No relapse", "Relapse"))
    ) %>%
    filter(!is.na(season_hot))
}

as_exposure <- function(x) {
  if (is.logical(x)) factor(x, levels = c(FALSE, TRUE), labels = c("No", "Yes")) else x
}

fit_lmm <- function(formula, data, tags) {
  m <- lmer(formula, data = data, REML = FALSE)
  tag_df <- as_tibble(tags)
  fe <- tidy(m, effects = "fixed", conf.int = TRUE) %>%
    select(term, estimate, std.error, statistic, df, p.value, conf.low, conf.high)
  av <- as.data.frame(anova(m))
  av <- tibble(term = rownames(av),
               F_value = av[["F value"]],
               NumDF = av[["NumDF"]],
               DenDF = av[["DenDF"]],
               p_F = av[["Pr(>F)"]])
  r2 <- tryCatch(performance::r2_nakagawa(m), error = function(e) NULL)
  icc_adj <- tryCatch(performance::icc(m)$ICC_adjusted, error = function(e) NA_real_)
  info <- tibble(formula = paste(deparse(formula, width.cutoff = 500), collapse = ""),
                 n_observations = nobs(m),
                 n_subjects = n_distinct(data$ID),
                 AIC = AIC(m), BIC = BIC(m),
                 R2_marginal    = if (is.null(r2)) NA_real_ else as.numeric(r2$R2_marginal),
                 R2_conditional = if (is.null(r2)) NA_real_ else as.numeric(r2$R2_conditional),
                 ICC_adjusted   = icc_adj)
  list(
    fe    = bind_cols(tag_df[rep(1, nrow(fe)), ], fe),
    anova = bind_cols(tag_df[rep(1, nrow(av)), ], av),
    info  = bind_cols(tag_df, info)
  )
}

covs <- "age + female + season_hot + relapse"

covs_madrs <- "age + female + season_hot"

get_analytic_ids <- function(df) {
  df %>%
    filter(!is.na(TST_mean) | !is.na(TST_sd) | !is.na(CPD_min_mean)) %>%
    distinct(ID) %>%
    pull(ID) %>%
    as.character()
}

add_person_decomposition <- function(d, var, prefix) {
  d <- d %>%
    group_by(ID) %>%
    mutate(.pm = mean(.data[[var]]), .wp = .data[[var]] - .pm) %>%
    ungroup()
  grand_mean <- d %>% distinct(ID, .pm) %>% summarise(m = mean(.pm)) %>% pull(m)
  d[[paste0(prefix, "_pm_c")]] <- d$.pm - grand_mean
  d[[paste0(prefix, "_wp")]]   <- d$.wp
  d %>% select(-.pm, -.wp)
}

add_result <- function(store, res) {
  store$fe[[length(store$fe) + 1]]       <- res$fe
  store$anova[[length(store$anova) + 1]] <- res$anova
  store$info[[length(store$info) + 1]]   <- res$info
  store
}

# ============================================================
# ANALYSES 3 - SLEEP-CIRCADIAN MEASURES AND DEPRESSIVE SYMPTOMS (Table 4)
# ------------------------------------------------------------
# Outcome: MADRS. Model 1: childhood trauma + covariates.
# Model 2: Model 1 + between-person (person mean, centred) and
# within-person (deviation from the person mean) components of each
# sleep-circadian measure. Both models use the same observations.
# Quarter relapse is not a covariate when MADRS is the outcome.
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>%
  prepare_data_vars()

t4 <- list(fe = list(), anova = list(), info = list())
t4_attenuation <- list()

for (sleep_var in c("log_CPD", "TST_sd")) {

  d <- prep_lmm_df(df, c("madrs_sum", "any_ctq_bin", sleep_var)) %>%
    mutate(
      any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                           labels = c("No trauma", "Any trauma")),
      madrs_sum = as.numeric(madrs_sum),
      sleep = as.numeric(.data[[sleep_var]])
    ) %>%
    filter(is.finite(sleep), is.finite(madrs_sum)) %>%
    add_person_decomposition("sleep", "sleep")

  f_m1       <- as.formula(paste("madrs_sum ~ study_quarter_c + any_ctq_bin +", covs_madrs, "+ (1 | ID)"))
  f_m2       <- as.formula(paste("madrs_sum ~ study_quarter_c + any_ctq_bin + sleep_pm_c + sleep_wp +", covs_madrs, "+ (1 | ID)"))
  f_m1_crude <- as.formula("madrs_sum ~ study_quarter_c + any_ctq_bin + (1 | ID)")
  f_m2_crude <- as.formula("madrs_sum ~ study_quarter_c + any_ctq_bin + sleep_pm_c + sleep_wp + (1 | ID)")

  tag <- function(model) list(block = "Table 4", sleep_variable = sleep_var, model = model)

  r_m1 <- fit_lmm(f_m1, d, tag("Model 1: trauma + covariates"))
  r_m2 <- fit_lmm(f_m2, d, tag("Model 2: + sleep between + within"))
  stopifnot(r_m1$info$n_observations == r_m2$info$n_observations)

  t4 <- add_result(t4, fit_lmm(f_m1_crude, d, tag("Model 1 unadjusted")))
  t4 <- add_result(t4, r_m1)
  t4 <- add_result(t4, fit_lmm(f_m2_crude, d, tag("Model 2 unadjusted")))
  t4 <- add_result(t4, r_m2)

  b1 <- r_m1$fe %>% filter(term == "any_ctq_binAny trauma")
  b2 <- r_m2$fe %>% filter(term == "any_ctq_binAny trauma")
  t4_attenuation[[sleep_var]] <- tibble(
    sleep_variable = sleep_var,
    n_observations = r_m1$info$n_observations,
    n_subjects = r_m1$info$n_subjects,
    trauma_b_model1 = b1$estimate, trauma_ci_low_model1 = b1$conf.low,
    trauma_ci_high_model1 = b1$conf.high, trauma_p_model1 = b1$p.value,
    trauma_b_model2 = b2$estimate, trauma_ci_low_model2 = b2$conf.low,
    trauma_ci_high_model2 = b2$conf.high, trauma_p_model2 = b2$p.value,
    pct_change_trauma_b = 100 * (b1$estimate - b2$estimate) / b1$estimate
  )
}

t4_fe <- bind_rows(t4$fe)
t4_attenuation_all <- bind_rows(t4_attenuation)

print(t4_fe %>% filter(term %in% c("any_ctq_binAny trauma", "sleep_pm_c", "sleep_wp")))
print(t4_attenuation_all)

wb <- createWorkbook()
addWorksheet(wb, "Fixed effects")
writeData(wb, "Fixed effects", t4_fe)
addWorksheet(wb, "Type III ANOVA")
writeData(wb, "Type III ANOVA", bind_rows(t4$anova))
addWorksheet(wb, "Models and n")
writeData(wb, "Models and n", bind_rows(t4$info))
addWorksheet(wb, "Attenuation")
writeData(wb, "Attenuation", t4_attenuation_all)
saveWorkbook(wb, "M4_trauma_sleep_madrs.xlsx", overwrite = TRUE)

cat("Excel exported successfully: M4_trauma_sleep_madrs.xlsx\n")

# ============================================================
# ANALYSES 4 - SENSITIVITY ANALYSES FOR TABLE 3
# ------------------------------------------------------------
# (i) euthymic quarters only; (ii) participants without relapse during
# follow-up; (iii) adjusted for concurrent MADRS instead of relapse.
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>% prepare_data_vars()

run_sensitivity_analyses <- function(outcome, df) {

  ctq_var <- "any_ctq_bin"

  model_vars <- c(
    "ID", "study_day", outcome, ctq_var,
    "age", "female", "season", "relapse"
  )

  # ---- 4. Prepare main dataset (used for primary + first two sensitivities) ----

  df_model <- df %>%
    select(all_of(model_vars)) %>%
    na.omit() %>%
    mutate(
      ID = factor(ID),
      female = factor(female),
      study_day = as.numeric(study_day),
      study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
      age = as.numeric(age),

      season_hot = case_when(
        season == "Hot season" ~ "Hot",
        season == "Cold season" ~ "Cold",
        TRUE ~ NA_character_
      ),
      season_hot = factor(season_hot, levels = c("Cold", "Hot")),

      any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                           labels = c("No trauma", "Any trauma")),
      relapse = factor(relapse, levels = c(0, 1),
                               labels = c("No relapse", "Relapse")),

      outcome_value = as.numeric(.data[[outcome]])
    ) %>%
    na.omit()

  # ---- 5. Sensitivity 1: euthymic windows only ----

  df_euthymic_quarters <- df_model %>%
    filter(relapse == "No relapse")

  model_euthymic_quarters <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + age + female + season_hot + (1 | ID),
    data = df_euthymic_quarters, REML = FALSE
  )

  summary(model_euthymic_quarters)

  # ---- 6. Sensitivity 2: exclude participants who ever relapsed ----

  relapse_by_subject <- df_model %>%
    group_by(ID) %>%
    summarise(ever_relapse = any(relapse == "Relapse"), .groups = "drop")

  df_never_relapse <- df_model %>%
    left_join(relapse_by_subject, by = "ID") %>%
    filter(ever_relapse == FALSE)

  model_never_relapse <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + age + female + season_hot + (1 | ID),
    data = df_never_relapse, REML = FALSE
  )

  summary(model_never_relapse)

  # ---- 7. Sensitivity 3: adjust for concurrent depressive symptoms (MADRS) ----

  df_model_madrs <- df %>%
    select(ID, study_day, all_of(outcome), any_ctq_bin, age, female,
           season, relapse, madrs_sum) %>%
    na.omit() %>%
    mutate(
      ID = factor(ID),
      female = factor(female),
      study_day = as.numeric(study_day),
      study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
      age = as.numeric(age),

      season_hot = case_when(
        season == "Hot season" ~ "Hot",
        season == "Cold season" ~ "Cold",
        TRUE ~ NA_character_
      ),
      season_hot = factor(season_hot, levels = c("Cold", "Hot")),

      any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                           labels = c("No trauma", "Any trauma")),
      relapse = factor(relapse, levels = c(0, 1),
                               labels = c("No relapse", "Relapse")),

      madrs_sum = as.numeric(madrs_sum),
      outcome_value = as.numeric(.data[[outcome]])
    ) %>%
    na.omit()

  model_madrs <- lmer(
    outcome_value ~ study_quarter_c + any_ctq_bin + madrs_sum +
      age + female + season_hot + (1 | ID),
    data = df_model_madrs, REML = FALSE
  )

  summary(model_madrs)

  fe_euthymic <- tidy(model_euthymic_quarters, effects = "fixed", conf.int = TRUE) %>%
    mutate(sensitivity = "1. Euthymic windows only")

  fe_never_relapse <- tidy(model_never_relapse, effects = "fixed", conf.int = TRUE) %>%
    mutate(sensitivity = "2. Excluding participants who ever relapsed")

  fe_madrs <- tidy(model_madrs, effects = "fixed", conf.int = TRUE) %>%
    mutate(sensitivity = "3. Adjusted for concurrent MADRS score")

  sensitivity_fixed_effects <- bind_rows(
    fe_euthymic, fe_never_relapse, fe_madrs
  ) %>%
    select(sensitivity, term, estimate, std.error, statistic, df,
           p.value, conf.low, conf.high)

  # ---- 9. Fit indices for all 3 sensitivity models ----

  r2_euthymic      <- r2(model_euthymic_quarters)
  r2_never_relapse <- r2(model_never_relapse)
  r2_madrs         <- r2(model_madrs)

  sensitivity_fit_indices <- data.frame(
    sensitivity = c(
      "1. Euthymic windows only",
      "2. Excluding participants who ever relapsed",
      "3. Adjusted for concurrent MADRS score"
    ),
    AIC = c(AIC(model_euthymic_quarters), AIC(model_never_relapse),
            AIC(model_madrs)),
    BIC = c(BIC(model_euthymic_quarters), BIC(model_never_relapse),
            BIC(model_madrs)),
    n_observations = c(nobs(model_euthymic_quarters), nobs(model_never_relapse),
                       nobs(model_madrs)),
    n_subjects = c(
      length(unique(df_euthymic_quarters$ID)),
      length(unique(df_never_relapse$ID)),
      length(unique(df_model_madrs$ID))
    ),
    R2_marginal = c(r2_euthymic$R2_marginal, r2_never_relapse$R2_marginal,
                    r2_madrs$R2_marginal),
    R2_conditional = c(r2_euthymic$R2_conditional, r2_never_relapse$R2_conditional,
                       r2_madrs$R2_conditional)
  )

  sensitivity_fixed_effects <- sensitivity_fixed_effects %>%
    left_join(sensitivity_fit_indices %>% select(sensitivity, n_subjects, n_observations),
              by = "sensitivity") %>%
    relocate(n_subjects, n_observations, .after = sensitivity)

  # ---- 10. Export to Excel ----

  output_file <- paste0("S1_sens_trauma_", outcome, ".xlsx")

  wb <- createWorkbook()

  addWorksheet(wb, "Fixed effects")
  writeData(wb, "Fixed effects", sensitivity_fixed_effects)

  addWorksheet(wb, "Fit indices")
  writeData(wb, "Fit indices", sensitivity_fit_indices)

  saveWorkbook(wb, output_file, overwrite = TRUE)

  cat("Excel exported successfully:", output_file, "\n")

  invisible(list(
    fixed_effects = sensitivity_fixed_effects,
    fit_indices = sensitivity_fit_indices
  ))
}

sensitivity_results_log_CPD <- run_sensitivity_analyses("log_CPD", df)
sensitivity_results_TST_sd  <- run_sensitivity_analyses("TST_sd", df)

# ============================================================
# ANALYSES 4b - SENSITIVITY ANALYSES FOR TABLE 4
# ------------------------------------------------------------
# (i) euthymic quarters only; (ii) participants without relapse during
# follow-up; (iii) adjusted for illness duration. Person means and
# within-person deviations are recalculated in each restricted sample.
# ============================================================

run_madrs_sleep_sensitivity <- function(sleep_var, df) {

  outcome <- "madrs_sum"
  ctq_var <- "any_ctq_bin"

  model_vars <- c(
    "ID", "study_day", outcome, ctq_var, sleep_var,
    "age", "female", "season", "relapse"
  )

  decompose_sleep <- function(d) {
    d <- d %>%
      group_by(ID) %>%
      mutate(.pm = mean(sleep_var_value), sleep_wp = sleep_var_value - .pm) %>%
      ungroup()
    gm <- d %>% distinct(ID, .pm) %>% summarise(m = mean(.pm)) %>% pull(m)
    d %>% mutate(sleep_pm_c = .pm - gm) %>% select(-.pm)
  }

  prep_model_df <- function(d, extra_vars = character(0)) {
    d %>%
      select(all_of(c(model_vars, extra_vars))) %>%
      na.omit() %>%
      mutate(
        ID = factor(ID),
        female = factor(female),
        study_day = as.numeric(study_day),
        study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
        age = as.numeric(age),
        sleep_var_value = as.numeric(.data[[sleep_var]]),
        season_hot = case_when(
          season == "Hot season" ~ "Hot",
          season == "Cold season" ~ "Cold",
          TRUE ~ NA_character_
        ),
        season_hot = factor(season_hot, levels = c("Cold", "Hot")),
        any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                             labels = c("No trauma", "Any trauma")),
        relapse = factor(relapse, levels = c(0, 1),
                         labels = c("No relapse", "Relapse")),
        outcome_value = as.numeric(.data[[outcome]])
      ) %>%
      na.omit()
  }

  # ---- Main dataset (used for sensitivities 1 and 2) ----
  df_model <- prep_model_df(df)

  # ---- Sensitivity 1: euthymic windows only ----
  df_euthymic_quarters <- df_model %>%
    filter(relapse == "No relapse") %>%
    decompose_sleep()

  model_euthymic_quarters <- lmer(
    outcome_value ~ study_quarter_c + sleep_pm_c + sleep_wp + any_ctq_bin +
      age + female + season_hot + (1 | ID),
    data = df_euthymic_quarters, REML = FALSE
  )

  # ---- Sensitivity 2: exclude participants who ever relapsed ----
  relapse_by_subject <- df_model %>%
    group_by(ID) %>%
    summarise(ever_relapse = any(relapse == "Relapse"), .groups = "drop")

  df_never_relapse <- df_model %>%
    left_join(relapse_by_subject, by = "ID") %>%
    filter(ever_relapse == FALSE) %>%
    decompose_sleep()

  model_never_relapse <- lmer(
    outcome_value ~ study_quarter_c + sleep_pm_c + sleep_wp + any_ctq_bin +
      age + female + season_hot + (1 | ID),
    data = df_never_relapse, REML = FALSE
  )

  # ---- Sensitivity 3: adjust for baseline illness chronicity ----
  df_model_chronicity <- prep_model_df(df, "duration_illness") %>%
    mutate(duration_illness = as.numeric(duration_illness)) %>%
    decompose_sleep()

  model_chronicity <- lmer(
    outcome_value ~ study_quarter_c + sleep_pm_c + sleep_wp + any_ctq_bin +
      duration_illness + age + female + season_hot + (1 | ID),
    data = df_model_chronicity, REML = FALSE
  )

  models <- list(
    "1. Euthymic windows only" = list(m = model_euthymic_quarters, d = df_euthymic_quarters),
    "2. Excluding participants who ever relapsed" = list(m = model_never_relapse, d = df_never_relapse),
    "3. Adjusted for baseline illness chronicity (duration_illness)" = list(m = model_chronicity, d = df_model_chronicity)
  )

  sensitivity_fixed_effects <- bind_rows(lapply(names(models), function(nm) {
    tidy(models[[nm]]$m, effects = "fixed", conf.int = TRUE) %>%
      mutate(sensitivity = nm)
  })) %>%
    mutate(sleep_variable = sleep_var) %>%
    select(sleep_variable, sensitivity, term, estimate, std.error, statistic, df,
           p.value, conf.low, conf.high)

  sensitivity_fit_indices <- bind_rows(lapply(names(models), function(nm) {
    m <- models[[nm]]$m
    r2m <- tryCatch(r2(m), error = function(e) NULL)
    data.frame(
      sleep_variable = sleep_var,
      sensitivity = nm,
      AIC = AIC(m), BIC = BIC(m),
      n_observations = nobs(m),
      n_subjects = length(unique(models[[nm]]$d$ID)),
      R2_marginal = if (is.null(r2m)) NA_real_ else as.numeric(r2m$R2_marginal),
      R2_conditional = if (is.null(r2m)) NA_real_ else as.numeric(r2m$R2_conditional),
      ICC_adjusted = tryCatch(performance::icc(m)$ICC_adjusted, error = function(e) NA_real_)
    )
  }))

  sensitivity_fixed_effects <- sensitivity_fixed_effects %>%
    left_join(sensitivity_fit_indices %>% select(sleep_variable, sensitivity, n_subjects, n_observations),
              by = c("sleep_variable", "sensitivity")) %>%
    relocate(n_subjects, n_observations, .after = sensitivity)

  list(
    fixed_effects = sensitivity_fixed_effects,
    fit_indices = sensitivity_fit_indices
  )
}

# ---- Run for both sleep predictors (TST_sd, log_CPD) and export ----

df_madrs_sens <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>% prepare_data_vars()

sleep_vars <- c("log_CPD", "TST_sd")

madrs_sensitivity_results <- lapply(sleep_vars, run_madrs_sleep_sensitivity, df = df_madrs_sens)
names(madrs_sensitivity_results) <- sleep_vars

madrs_sensitivity_fixed_effects_all <- bind_rows(lapply(madrs_sensitivity_results, `[[`, "fixed_effects"))
madrs_sensitivity_fit_indices_all   <- bind_rows(lapply(madrs_sensitivity_results, `[[`, "fit_indices"))

output_file <- "S2_sens_sleep_madrs.xlsx"

wb <- createWorkbook()

addWorksheet(wb, "Fixed effects")
writeData(wb, "Fixed effects", madrs_sensitivity_fixed_effects_all)

addWorksheet(wb, "Fit indices")
writeData(wb, "Fit indices", madrs_sensitivity_fit_indices_all)

saveWorkbook(wb, output_file, overwrite = TRUE)

cat("Excel exported successfully:", output_file, "\n")

# ============================================================
# ANALYSES 7 - ALTERNATIVE CTQ EXPOSURES
# ------------------------------------------------------------
# Number of CTQ subscales above the moderate cut-off (0-5) and CTQ
# total score (per 10 points), for both aims.
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>%
  prepare_data_vars()

exposures <- c("ctq_total_10", "n_ctq_pos")

wb7 <- list(fe = list(), anova = list(), info = list())

# ---- 7a. Trauma -> sleep ----
for (outcome in c("log_CPD", "TST_sd")) {
  for (expo in exposures) {
    d <- prep_lmm_df(df, c(outcome, expo)) %>%
      mutate(exposure = as_exposure(.data[[expo]]),
             outcome_value = as.numeric(.data[[outcome]]))
    f1 <- as.formula(paste("outcome_value ~ study_quarter_c + exposure +", covs, "+ (1 | ID)"))
    tags <- list(block = "7a Trauma -> sleep", outcome = outcome, exposure = expo)
    wb7 <- add_result(wb7, fit_lmm(f1, d, c(tags, model = "Model 1: main effect")))
  }
}

for (sleep_var in c("log_CPD", "TST_sd")) {
  for (expo in exposures) {
    d <- prep_lmm_df(df, c("madrs_sum", sleep_var, expo)) %>%
      mutate(exposure = as_exposure(.data[[expo]]),
             sleep = as.numeric(.data[[sleep_var]]),
             outcome_value = as.numeric(madrs_sum)) %>%
      filter(is.finite(sleep), is.finite(outcome_value)) %>%
      add_person_decomposition("sleep", "sleep")
    f_m1 <- as.formula(paste("outcome_value ~ study_quarter_c + exposure +", covs_madrs, "+ (1 | ID)"))
    f_m2 <- as.formula(paste("outcome_value ~ study_quarter_c + exposure + sleep_pm_c + sleep_wp +", covs_madrs, "+ (1 | ID)"))
    tags <- list(block = paste("7c Table 4:", sleep_var), outcome = "madrs_sum", exposure = expo)
    wb7 <- add_result(wb7, fit_lmm(f_m1, d, c(tags, model = "Model 1: exposure + covariates")))
    wb7 <- add_result(wb7, fit_lmm(f_m2, d, c(tags, model = "Model 2: + sleep between + within")))
  }
}

fe7 <- bind_rows(wb7$fe)

summary7 <- fe7 %>%
  filter(grepl("^exposure|^sleep_pm_c$|^sleep_wp$", term)) %>%
  select(block, outcome, exposure, model, term, estimate, std.error,
         conf.low, conf.high, p.value)

wb <- createWorkbook()
addWorksheet(wb, "Summary exposure terms")
writeData(wb, "Summary exposure terms", summary7)
addWorksheet(wb, "Fixed effects")
writeData(wb, "Fixed effects", fe7)
addWorksheet(wb, "Type III ANOVA")
writeData(wb, "Type III ANOVA", bind_rows(wb7$anova))
addWorksheet(wb, "Models and n")
writeData(wb, "Models and n", bind_rows(wb7$info))
saveWorkbook(wb, "S4_ctq_alternative_exposures.xlsx", overwrite = TRUE)

cat("Excel exported successfully: S4_ctq_alternative_exposures.xlsx\n")

# ============================================================
# ANALYSES 8 - INTRACLASS CORRELATION COEFFICIENTS
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>%
  prepare_data_vars()

icc_unconditional <- function(d, var) {
  d$.y <- as.numeric(d[[var]])
  m0 <- lmer(.y ~ 1 + (1 | ID), data = d, REML = TRUE)
  performance::icc(m0)$ICC_adjusted
}

icc_row <- function(model_label, outcome, d, formula, predictor_icc_var = NULL) {
  m <- lmer(formula, data = d, REML = FALSE)
  ic <- performance::icc(m)
  tibble(
    model = model_label,
    outcome = outcome,
    n_observations = nobs(m),
    n_subjects = n_distinct(d$ID),
    ICC_unconditional = icc_unconditional(d, outcome),
    ICC_adjusted = ic$ICC_adjusted,
    sleep_predictor = ifelse(is.null(predictor_icc_var), NA_character_, predictor_icc_var),
    ICC_unconditional_sleep_predictor = ifelse(is.null(predictor_icc_var), NA_real_,
                                              icc_unconditional(d, predictor_icc_var))
  )
}

icc_rows <- list()

# ---- Table 3: trauma -> sleep (Model 1) ----
for (outcome in c("log_CPD", "TST_sd")) {
  d <- prep_lmm_df(df, c(outcome, "any_ctq_bin")) %>%
    mutate(any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                                labels = c("No trauma", "Any trauma")))
  f <- as.formula(paste(outcome, "~ study_quarter_c + any_ctq_bin +", covs, "+ (1 | ID)"))
  icc_rows[[length(icc_rows) + 1]] <- icc_row("Table 3: trauma -> sleep", outcome, d, f)
}

# ---- Table 4: Model 1 and Model 2 (ANALYSES 3) ----
for (sleep_var in c("TST_sd", "log_CPD")) {
  d <- prep_lmm_df(df, c("madrs_sum", "any_ctq_bin", sleep_var)) %>%
    mutate(madrs_sum = as.numeric(madrs_sum),
           any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                                labels = c("No trauma", "Any trauma")),
           sleep = as.numeric(.data[[sleep_var]])) %>%
    add_person_decomposition("sleep", "sleep")

  f1 <- as.formula(paste("madrs_sum ~ study_quarter_c + any_ctq_bin +", covs_madrs, "+ (1 | ID)"))
  fw <- as.formula(paste("madrs_sum ~ study_quarter_c + any_ctq_bin + sleep_pm_c + sleep_wp +", covs_madrs, "+ (1 | ID)"))

  icc_rows[[length(icc_rows) + 1]] <- icc_row(paste("Table 4 Model 1 (trauma), sample", sleep_var), "madrs_sum", d, f1, sleep_var)
  icc_rows[[length(icc_rows) + 1]] <- icc_row(paste("Table 4 Model 2 (+ between/within", sleep_var, ")"), "madrs_sum", d, fw, sleep_var)
}

icc_table <- bind_rows(icc_rows) %>%
  mutate(across(starts_with("ICC"), ~ round(.x, 3)))

print(icc_table)

wb <- createWorkbook()
addWorksheet(wb, "ICC")
writeData(wb, "ICC", icc_table)
saveWorkbook(wb, "QC_ICC.xlsx", overwrite = TRUE)

cat("Excel exported successfully: QC_ICC.xlsx\n")

# ============================================================
# ANALYSES 9 - VALID NIGHTS BY CHILDHOOD TRAUMA GROUP
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>%
  prepare_data_vars()

analytic_ids <- get_analytic_ids(df)

quarter_labels <- c("month_3"  = "T3",
                    "month_6"  = "T6",
                    "month_9"  = "T9",
                    "month_12" = "T12")

nights <- df %>%
  filter(as.character(ID) %in% analytic_ids,
         visit %in% names(quarter_labels),
         !is.na(any_ctq_bin)) %>%
  mutate(
    quarter = factor(quarter_labels[visit], levels = c("T3", "T6", "T9", "T12")),
    group = factor(any_ctq_bin, levels = c(TRUE, FALSE), labels = c("Any trauma", "No trauma")),
    TST_nobs = coalesce(as.numeric(TST_nobs), 0),
    CPD_nobs = coalesce(as.numeric(CPD_min_nobs), 0),
    window_days = as.numeric(window_days),
    coverage_pct = 100 * TST_nobs / window_days,
    TST_valid = TST_nobs >= MIN_VALID,
    CPD_valid = CPD_nobs >= MIN_VALID,
    madrs_sum = as.numeric(madrs_sum)
  )

fmt_med <- function(x) sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE),
                               quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
fmt_ms  <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
mw_p    <- function(x, g) tryCatch(suppressWarnings(wilcox.test(x ~ g)$p.value), error = function(e) NA_real_)

summarise_nights <- function(d) {
  d %>%
    group_by(group) %>%
    summarise(
      windows = n(),
      windows_valid_TST = sum(TST_valid),
      pct_valid_TST = round(100 * mean(TST_valid), 1),
      windows_valid_CPD = sum(CPD_valid),
      pct_valid_CPD = round(100 * mean(CPD_valid), 1),
      TST_nights_median_IQR = fmt_med(TST_nobs),
      TST_nights_mean_SD = fmt_ms(TST_nobs),
      CPD_nights_median_IQR = fmt_med(CPD_nobs),
      coverage_pct_mean_SD = fmt_ms(coverage_pct),
      .groups = "drop"
    )
}

by_quarter <- bind_rows(
  lapply(levels(nights$quarter), function(q) {
    dq <- nights %>% filter(quarter == q)
    summarise_nights(dq) %>%
      mutate(quarter = q,
             p_MW_TST_nights = mw_p(dq$TST_nobs, dq$group),
             p_MW_CPD_nights = mw_p(dq$CPD_nobs, dq$group))
  }),
  summarise_nights(nights) %>%
    mutate(quarter = "All follow-up",
           p_MW_TST_nights = mw_p(nights$TST_nobs, nights$group),
           p_MW_CPD_nights = mw_p(nights$CPD_nobs, nights$group))
) %>%
  relocate(quarter) %>%
  mutate(across(starts_with("p_MW"), ~ signif(.x, 3)))

participant_level <- nights %>%
  group_by(ID, group) %>%
  summarise(valid_TST_windows = sum(TST_valid),
            mean_TST_nights = mean(TST_nobs), .groups = "drop")

participant_summary <- participant_level %>%
  group_by(group) %>%
  summarise(participants = n(),
            valid_TST_windows_mean_SD = fmt_ms(valid_TST_windows),
            TST_nights_per_window_median_IQR = fmt_med(mean_TST_nights),
            .groups = "drop") %>%
  mutate(p_MW_valid_windows = signif(mw_p(participant_level$valid_TST_windows, participant_level$group), 3),
         p_MW_nights = signif(mw_p(participant_level$mean_TST_nights, participant_level$group), 3))

madrs_by_validity <- nights %>%
  filter(!is.na(madrs_sum)) %>%
  mutate(window = ifelse(CPD_valid, "Valid CPD window", "No valid CPD window")) %>%
  group_by(group, window) %>%
  summarise(visits = n(),
            participants = n_distinct(ID),
            MADRS_mean = round(mean(madrs_sum), 2),
            MADRS_SD = round(sd(madrs_sum), 2),
            .groups = "drop")

madrs_tests <- nights %>%
  filter(!is.na(madrs_sum)) %>%
  group_by(group) %>%
  summarise(p_MW_valid_vs_not = signif(mw_p(madrs_sum, CPD_valid), 3), .groups = "drop")

madrs_by_validity <- madrs_by_validity %>% left_join(madrs_tests, by = "group")

print(by_quarter)
print(participant_summary)
print(madrs_by_validity)

wb <- createWorkbook()
addWorksheet(wb, "Nights by quarter")
writeData(wb, "Nights by quarter", by_quarter)
addWorksheet(wb, "Participant level")
writeData(wb, "Participant level", participant_summary)
addWorksheet(wb, "MADRS by validity")
writeData(wb, "MADRS by validity", madrs_by_validity)
addWorksheet(wb, "Notes")
writeData(wb, "Notes", tibble(note = c(
  paste0("Analytic sample, follow-up visits T3-T12. Valid window = at least ", MIN_VALID,
         " valid nights (from DATA_FILE: ", DATA_FILE, ")."),
  "Nights = days with a non-missing value in the window (TST_nobs; CPD_min_nobs for CPD). Windows without any recording count as 0 nights.",
  "Coverage = valid TST nights / days in the window (up to 91).",
  "MADRS by validity uses CPD windows (primary outcome). Mann-Whitney tests are descriptive (observations are not independent within participants)."
)))
saveWorkbook(wb, "Desc_valid_nights_by_trauma.xlsx", overwrite = TRUE)

cat("Excel exported successfully: Desc_valid_nights_by_trauma.xlsx\n")

# ============================================================
# ANALYSES 10 - ADDITIONAL DESCRIPTIVE AND SENSITIVITY ANALYSES
# ------------------------------------------------------------
# 10a valid quarters per participant in each model sample;
# 10b Table 3 and Table 4 models re-estimated on the common sample of
# quarters with valid log-CPD and TST variability;
# 10c Table 4 Model 2 without separating between- and within-person
# components.
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>%
  prepare_data_vars()

as_trauma_factor <- function(x) factor(x, levels = c(FALSE, TRUE),
                                       labels = c("No trauma", "Any trauma"))

sample_aim1 <- function(df, sleep_var) {
  prep_lmm_df(df, c(sleep_var, "any_ctq_bin")) %>%
    mutate(any_ctq_bin = as_trauma_factor(any_ctq_bin),
           sleep = as.numeric(.data[[sleep_var]])) %>%
    filter(is.finite(sleep))
}

sample_aim2 <- function(df, sleep_var) {
  prep_lmm_df(df, c("madrs_sum", "any_ctq_bin", sleep_var)) %>%
    mutate(any_ctq_bin = as_trauma_factor(any_ctq_bin),
           madrs_sum = as.numeric(madrs_sum),
           sleep = as.numeric(.data[[sleep_var]])) %>%
    filter(is.finite(sleep), is.finite(madrs_sum)) %>%
    add_person_decomposition("sleep", "sleep")
}

# ---- 10a. Valid quarters per participant ----
quarters_summary <- function(d, label) {
  per_id <- d %>% count(ID, name = "n_quarters")
  tibble(
    model = label,
    n_participants = nrow(per_id),
    n_observations = nrow(d),
    with_4_quarters = sum(per_id$n_quarters == 4),
    with_3_quarters = sum(per_id$n_quarters == 3),
    with_2_quarters = sum(per_id$n_quarters == 2),
    with_1_quarter  = sum(per_id$n_quarters == 1),
    with_5plus_quarters = sum(per_id$n_quarters >= 5),
    mean_quarters = round(mean(per_id$n_quarters), 2),
    median_quarters = median(per_id$n_quarters),
    n_participants_2plus = sum(per_id$n_quarters >= 2)
  )
}

quarters_table <- bind_rows(
  quarters_summary(sample_aim1(df, "log_CPD"), "Aim 1 (Table 3): log-CPD"),
  quarters_summary(sample_aim1(df, "TST_sd"),  "Aim 1 (Table 3): TST SD"),
  quarters_summary(sample_aim2(df, "log_CPD"), "Aim 2 (Table 4): log-CPD"),
  quarters_summary(sample_aim2(df, "TST_sd"),  "Aim 2 (Table 4): TST SD")
)

print(quarters_table)

wb <- createWorkbook()
addWorksheet(wb, "Quarters per participant")
writeData(wb, "Quarters per participant", quarters_table)
saveWorkbook(wb, "Desc_quarters_per_participant.xlsx", overwrite = TRUE)
cat("Excel exported successfully: Desc_quarters_per_participant.xlsx\n")

# ---- 10b. Common sample: both measures on the same windows ----
common_windows <- df %>%
  mutate(TST_sd = as.numeric(TST_sd), log_CPD = as.numeric(log_CPD)) %>%
  filter(is.finite(TST_sd), is.finite(log_CPD)) %>%
  distinct(ID, study_day)

df_common <- df %>% semi_join(common_windows, by = c("ID", "study_day"))

common <- list(fe = list(), anova = list(), info = list())

for (sleep_var in c("log_CPD", "TST_sd")) {

  d1 <- sample_aim1(df_common, sleep_var)
  f1 <- as.formula(paste(sleep_var, "~ study_quarter_c + any_ctq_bin +", covs, "+ (1 | ID)"))
  common <- add_result(common, fit_lmm(f1, d1, list(
    aim = "Aim 1 (Table 3 Model 1)", sleep_variable = sleep_var, sample = "Common windows")))

  d2 <- sample_aim2(df_common, sleep_var)
  f2 <- as.formula(paste("madrs_sum ~ study_quarter_c + any_ctq_bin + sleep_pm_c + sleep_wp +",
                         covs_madrs, "+ (1 | ID)"))
  common <- add_result(common, fit_lmm(f2, d2, list(
    aim = "Aim 2 (Table 4 Model 2)", sleep_variable = sleep_var, sample = "Common windows")))
}

common_fe   <- bind_rows(common$fe)
common_info <- bind_rows(common$info)

main_aim1 <- read_excel("M1_trauma_sleep.xlsx", sheet = "Fixed effects") %>%
  filter(model == "Model 1: + any_ctq_bin", term == "any_ctq_binAny trauma") %>%
  transmute(aim = "Aim 1 (Table 3 Model 1)", sleep_variable = outcome, term,
            main_estimate = estimate, main_conf.low = conf.low,
            main_conf.high = conf.high, main_p = p.value)

main_aim1_n <- read_excel("M1_trauma_sleep.xlsx", sheet = "Dataset info") %>%
  transmute(aim = "Aim 1 (Table 3 Model 1)", sleep_variable = outcome,
            main_n_subjects = n_subjects, main_n_observations = n_observations)

main_aim2 <- read_excel("M4_trauma_sleep_madrs.xlsx", sheet = "Fixed effects") %>%
  filter(model == "Model 2: + sleep between + within",
         term %in% c("sleep_pm_c", "sleep_wp")) %>%
  transmute(aim = "Aim 2 (Table 4 Model 2)", sleep_variable, term,
            main_estimate = estimate, main_conf.low = conf.low,
            main_conf.high = conf.high, main_p = p.value)

main_aim2_n <- read_excel("M4_trauma_sleep_madrs.xlsx", sheet = "Models and n") %>%
  filter(model == "Model 2: + sleep between + within") %>%
  transmute(aim = "Aim 2 (Table 4 Model 2)", sleep_variable,
            main_n_subjects = n_subjects, main_n_observations = n_observations)

common_vs_main <- common_fe %>%
  filter((aim == "Aim 1 (Table 3 Model 1)" & term == "any_ctq_binAny trauma") |
         (aim == "Aim 2 (Table 4 Model 2)" & term %in% c("sleep_pm_c", "sleep_wp"))) %>%
  left_join(common_info %>% select(aim, sleep_variable, n_subjects, n_observations),
            by = c("aim", "sleep_variable")) %>%
  select(aim, sleep_variable, term, n_subjects, n_observations,
         estimate, conf.low, conf.high, p.value) %>%
  left_join(bind_rows(main_aim1, main_aim2), by = c("aim", "sleep_variable", "term")) %>%
  left_join(bind_rows(main_aim1_n, main_aim2_n), by = c("aim", "sleep_variable")) %>%
  arrange(aim, sleep_variable, term)

print(common_vs_main)

wb <- createWorkbook()
addWorksheet(wb, "Common vs main")
writeData(wb, "Common vs main", common_vs_main)
addWorksheet(wb, "Fixed effects")
writeData(wb, "Fixed effects", common_fe)
addWorksheet(wb, "Type III ANOVA")
writeData(wb, "Type III ANOVA", bind_rows(common$anova))
addWorksheet(wb, "Models and n")
writeData(wb, "Models and n", common_info)
saveWorkbook(wb, "S5_sens_common_sample.xlsx", overwrite = TRUE)
cat("Excel exported successfully: S5_sens_common_sample.xlsx\n")

# ---- 10c. Non-decomposed sleep -> MADRS ----
nondec <- list(fe = list(), anova = list(), info = list())

for (sleep_var in c("log_CPD", "TST_sd")) {
  d <- sample_aim2(df, sleep_var)
  f_raw <- as.formula(paste("madrs_sum ~ study_quarter_c + any_ctq_bin + sleep +",
                            covs_madrs, "+ (1 | ID)"))
  f_raw_crude <- as.formula("madrs_sum ~ study_quarter_c + any_ctq_bin + sleep + (1 | ID)")
  tag <- function(model) list(block = "Non-decomposed", sleep_variable = sleep_var, model = model)
  nondec <- add_result(nondec, fit_lmm(f_raw_crude, d, tag("Model 2 raw sleep, unadjusted")))
  nondec <- add_result(nondec, fit_lmm(f_raw, d, tag("Model 2 raw sleep")))
}

nondec_fe <- bind_rows(nondec$fe)
print(nondec_fe %>% filter(term %in% c("sleep", "any_ctq_binAny trauma")))

wb <- createWorkbook()
addWorksheet(wb, "Fixed effects")
writeData(wb, "Fixed effects", nondec_fe)
addWorksheet(wb, "Type III ANOVA")
writeData(wb, "Type III ANOVA", bind_rows(nondec$anova))
addWorksheet(wb, "Models and n")
writeData(wb, "Models and n", bind_rows(nondec$info))
saveWorkbook(wb, "S6_sleep_madrs_nondecomposed.xlsx", overwrite = TRUE)
cat("Excel exported successfully: S6_sleep_madrs_nondecomposed.xlsx\n")

# ============================================================
# MULTIPLE TESTING - HOLM CORRECTION BY FAMILY
# ------------------------------------------------------------
# Family 1: childhood trauma -> log-CPD and TST variability (k = 2).
# Family 2: between- and within-person components -> MADRS (k = 4).
# Covariates and sensitivity analyses are not corrected.
# ============================================================

family1 <- read_excel("M1_trauma_sleep.xlsx", sheet = "Fixed effects") %>%
  filter(model == "Model 1: + any_ctq_bin",
         term == "any_ctq_binAny trauma",
         outcome %in% c("log_CPD", "TST_sd")) %>%
  transmute(family = "Family 1: trauma -> sleep (Aim 1)",
            hypothesis = ifelse(outcome == "log_CPD", "H1 (primary outcome: log-CPD)",
                                "H1 (secondary outcome: TST variability)"),
            outcome, predictor = "Any childhood trauma",
            estimate, std.error, conf.low, conf.high, p.value)

family2 <- read_excel("M4_trauma_sleep_madrs.xlsx", sheet = "Fixed effects") %>%
  filter(block == "Table 4",
         model == "Model 2: + sleep between + within",
         term %in% c("sleep_pm_c", "sleep_wp")) %>%
  transmute(family = "Family 2: sleep -> MADRS (Aim 2)",
            hypothesis = "H2",
            outcome = "madrs_sum",
            predictor = paste0(sleep_variable,
                               ifelse(term == "sleep_pm_c", " (between-person)", " (within-person)")),
            estimate, std.error, conf.low, conf.high, p.value)

stopifnot(nrow(family1) == 2, nrow(family2) == 4)

holm_table <- bind_rows(family1, family2) %>%
  group_by(family) %>%
  mutate(k_tests = n(),
         p_holm = p.adjust(p.value, method = "holm")) %>%
  ungroup() %>%
  mutate(significant_holm = p_holm < 0.05)

print(holm_table)

wb_holm <- createWorkbook()
addWorksheet(wb_holm, "Holm by family")
writeData(wb_holm, "Holm by family", holm_table)
saveWorkbook(wb_holm, "M5_holm_families.xlsx", overwrite = TRUE)

cat("Excel exported successfully: M5_holm_families.xlsx\n")

# ============================================================
# ANALYSES 5 - ESTIMATED MARGINAL MEANS BY QUARTER
# ------------------------------------------------------------
# Estimated marginal means and pairwise trauma contrasts at 3, 6, 9
# and 12 months from the Table 3 models.
# ============================================================

df <- read_excel(DATA_FILE, sheet = DATA_SHEET) %>% prepare_data_vars()

prepare_data <- function(df, outcome) {
  df %>%
    select(ID, study_day, visit, all_of(outcome), any_ctq_bin,
           age, female, season, relapse) %>%
    na.omit() %>%
    mutate(
      ID = factor(ID),
      female = factor(female),
      study_day = as.numeric(study_day),
      study_quarter_c = (study_day - mean(study_day, na.rm = TRUE)) / 91.25,
      age = as.numeric(age),
      season_hot = case_when(
        season == "Hot season" ~ "Hot",
        season == "Cold season" ~ "Cold",
        TRUE ~ NA_character_
      ),
      season_hot = factor(season_hot, levels = c("Cold", "Hot")),
      any_ctq_bin = factor(any_ctq_bin, levels = c(FALSE, TRUE),
                           labels = c("No trauma", "Any trauma")),
      relapse = factor(relapse, levels = c(0, 1),
                               labels = c("No relapse", "Relapse")),
      outcome_value = as.numeric(.data[[outcome]])
    ) %>%
    na.omit()
}

df_cpd     <- prepare_data(df, "log_CPD")
df_tst     <- prepare_data(df, "TST_sd")

model_cpd <- lmer(
  outcome_value ~ study_quarter_c + any_ctq_bin + age + female +
    season_hot + relapse + (1 | ID),
  data = df_cpd, REML = FALSE
)

model_tst <- lmer(
  outcome_value ~ study_quarter_c + any_ctq_bin + age + female +
    season_hot + relapse + (1 | ID),
  data = df_tst, REML = FALSE
)

time_marks_days <- c(91.25, 182.5, 273.75, 365)

get_emm_at <- function(model, data, study_day_vals) {
  mean_study_day <- mean(data$study_day, na.rm = TRUE)
  study_quarter_c_vals <- (study_day_vals - mean_study_day) / 91.25

  emm <- emmeans(model, ~ any_ctq_bin | study_quarter_c,
                 at = list(study_quarter_c = study_quarter_c_vals))
  emm_df <- as.data.frame(emm)
  emm_df$study_day <- emm_df$study_quarter_c * 91.25 + mean_study_day
  emm_df
}

emm_outcome_specs <- list(
  list(label = "log_CPD",  model = model_cpd,     data = df_cpd),
  list(label = "TST_sd",   model = model_tst,     data = df_tst)
)

all_table_S1 <- list()
all_table_S2 <- list()

for (spec in emm_outcome_specs) {

  mean_study_day_i <- mean(spec$data$study_day, na.rm = TRUE)
  time_marks_c_i    <- (time_marks_days - mean_study_day_i) / 91.25

  emm_grid_i <- emmeans(spec$model, ~ any_ctq_bin | study_quarter_c,
                         at = list(study_quarter_c = time_marks_c_i))

  table_S1_i <- as.data.frame(emm_grid_i) %>%
    mutate(time_point = rep(1:4, each = 2), outcome = spec$label) %>%
    select(outcome, time_point, any_ctq_bin, emmean, SE, lower.CL, upper.CL)

  table_S2_i <- as.data.frame(pairs(emm_grid_i, by = "study_quarter_c", reverse = TRUE)) %>%
    mutate(time_point = rep(1:4, each = 1), outcome = spec$label) %>%
    select(outcome, time_point, contrast, estimate, SE, df, t.ratio, p.value)

  all_table_S1[[spec$label]] <- table_S1_i
  all_table_S2[[spec$label]] <- table_S2_i
}

table_S1 <- bind_rows(all_table_S1)
table_S2 <- bind_rows(all_table_S2)

wb_s <- createWorkbook()
addWorksheet(wb_s, "Table S1 EMM")
writeData(wb_s, "Table S1 EMM", table_S1)
addWorksheet(wb_s, "Table S2 Pairwise")
writeData(wb_s, "Table S2 Pairwise", table_S2)
saveWorkbook(wb_s, "EMM_by_quarter.xlsx", overwrite = TRUE)

cat("Excel exported successfully: EMM_by_quarter.xlsx\n")

# ============================================================
# SESSION INFO
# ============================================================

writeLines(capture.output(sessionInfo()), "sessionInfo_pipeline.txt")
cat("Session info written to sessionInfo_pipeline.txt\n")
