################################################################################
# SEQTRIALS PIPELINE - prepare the input for SEQTaRget::SEQuential()
# Here, we define all SEQTaRget settings: outcomes, covariates, model formulas and analyses (then run_it via seqtarget.R)
#
# Input: output/seqtrials/data/data_seqtrials_<outcome>.arrow (person-interval data from data_process_seqtrials.R, one row per person per 30-day interval)
# Output: output/seqtrials/seqtarget/
# - input_<outcome>.arrow: the data passed to SEQuential(), model columns only, one per outcome
# - spec.rds: the outcomes and, for each analysis, the SEQuential() arguments and the SEQopts() options, as plain lists
# - formulas.csv: all model formulas (the same for all outcomes), for the protocol / output checking
# - summary_midpoint6.csv: counts of people, trial starts and events per outcome (midpoint 6 rounded)
# Estimand: effect of starting metformin (mono, as first antidiabetic drug) vs not starting any antidiabetic drug, within 30 days of each trial start, on the risk of the outcome (primary: severe COVID-19 = COVID-19 hospitalisation or COVID-19 death)
# - competing event (e.g. non-COVID-19 death) = total effect; rows end at the event
# - loss to follow-up (deregistration) = censoring, adjusted with inverse probability of censoring weights
# Analyses:
# - ITT: treatment as at the trial start, starting metformin later in the control arm is ignored
# - PP: control arm censored when starting any antidiabetic drug (deviation), adjusted with inverse probability of treatment weights. The treated arm cannot deviate (sustained use assumed)
#
# Some notes re SEQTaRget:
# - Each row with eligible = 1 starts a trial. SEQTaRget then expands the trials itself. "trial" = time of the trial start (= time since T2DM diagnosis, max 6mo). "followup" = intervals since the trial start.
# - Baseline copies of the time-varying covariates get the suffix _bas (values at the trial start row)
# - Risks are predicted from the outcome model by setting treat_bas to 0 / 1 and varying ONLY followup: all other terms stay at their trial-start values
#   Hence the outcome model only contains fixed covariates, _bas covariates, trial and followup
# - weight.preexpansion = FALSE: the weight models are fit on the expanded data, rows with followup > 0 only, the weight at followup 0 is 1. Hence, baseline confounding is handled by the outcome model only (covariates at the trial start), in ITT and PP. The weights only handle deviations (PPA) and LTFU after the trial start.
#   This also keeps the rows before a person's first eligible trial out of all models (even though these rows are part of the dataset)
# - Spline terms as "ns(x, df = N)" get their knots fixed by SEQTaRget from the data before fitting, with knots = equally spaced quantiles, and boundary knots = range. SEQTaRget computes the knot positions once, on the full data, and keeps them fixed, so, the same knots are used in every model, in every bootstrap resample and when predicting risks. Hence, the spline means the same thing everywhere, and resampled data with slightly different quantiles do not impact/move the knots!
# - No NA allowed in any column used in a model (!!) and every factor level must occur in at least one of the model rows (!!)
################################################################################

################################################################################
# 0.0 Import libraries and functions
################################################################################
library('arrow')
library('readr')
library('here')
library('dplyr')
source(here::here("analysis", "functions", "utility.R")) # for midpoint 6 rounding
source(here::here("analysis", "seqtrials", "functions", "fn_seqtarget_helpers.R")) # input check, deviating control trials

################################################################################
# 0.1 Settings
################################################################################
# Outcomes: one row per dataset data_seqtrials_<outcome>.arrow (labels for the outputs) - to be completed with all further secondary outcomes
outcomes <- tribble(
  ~outcome,       ~outcome_label,      ~compevent_label,
  "severecovid",  "COVID-19-related hospitalisation or COVID-19-related death",   "Non-COVID-19-related death"
)

MAX_TRIAL_TIME <- 6L # trials 0...6
threshold <- 6 # midpoint rounding

# Follow-up: 24 intervals of 30 days = 720 days
# SEQTaRget predicts followup 0..SURVIVAL_MAX and reports the risk at SURVIVAL_MAX + 1.
SURVIVAL_MAX <- 23L
RISK_TIMES <- c(6L, 12L, 18L, 24L) # (6, 12, 18, 24 months)

# Bootstrap for the confidence intervals (m-out-of-n, SEQTaRget rescales in the end to the full sample, "rescale_boot")
BOOTSTRAP <- TRUE
N_BOOT <- 200L # TBA
BOOT_SAMPLE <- 0.8 # input "bootstrap.sample" (0.8 is default) -> m-out-of-n; draw_rescaled = estimate + sqrt(0.8) × (draw − estimate)
SEED <- 20261222L

out_dir <- here::here("output", "seqtrials", "seqtarget")
fs::dir_create(out_dir)

################################################################################
# 1.0 Covariates and their functional form
################################################################################
# One row per covariate:
# - type: fixed (same in all rows) or time-varying (SEQTaRget adds the baseline copy <name>_bas)
# - spline_df: how the covariate enters ALL models (outcome, competing event, treatment and LTFU weights)
#   NA = as it is: cov_cat_ = categorical (one indicator per level), cov_bin_ = 0/1 indicator
#   k = natural cubic spline ns(<name>, df = k): k coefficients, k - 1 interior knots at quantiles
# Continuous covariates:
# - age: df 4. Risk of severe COVID-19 rises steeply and non-linearly with age, and age also drives prescribing
# - HbA1c: df 3. Strong predictor of starting metformin (and restricted to <= 75 mmol/mol, at start, by eligibility), so curve bending once or twice probably ok
# - consultation rate (previous year, capped at 365): df 3. Probably right-skewed. Curve bending once or twice probably ok
# - calendar time of the interval start (30-day units since study start): df 5. Risk of severe COVID-19 changed in waves over calendar time. Without interaction with follow-up, see 1.1
# - counts of HbA1c tests and lifestyle advice codes (2 years before the interval start): categories, see 2.0
covariate_forms <- tribble(
  ~var,                               ~type,          ~spline_df,
  # fixed (at the T2DM diagnosis)
  "cov_cat_sex",                      "fixed",        NA,
  "cov_cat_ethnicity",                "fixed",        NA,
  "cov_bin_healthcare_worker",        "fixed",        NA,
  "cov_bin_prediabetes",              "fixed",        NA,
  "cov_cat_deprivation_5",            "fixed",        NA,
  "cov_cat_rural_urban",              "fixed",        NA,
  "cov_cat_region",                   "fixed",        NA,
  # time-varying (value at each interval start, or just before the treatment change)
  "cov_num_age",                      "time_varying", 4,
  "cov_cat_smoking_status",           "time_varying", NA,
  "cov_num_consrate",                 "time_varying", 3,
  "cov_cat_counthba1c",               "time_varying", NA,
  "cov_cat_countlifestyle",           "time_varying", NA,
  "cov_bin_ami",                      "time_varying", NA,
  "cov_bin_all_stroke",               "time_varying", NA,
  "cov_bin_other_arterial_embolism",  "time_varying", NA,
  "cov_bin_vte",                      "time_varying", NA,
  "cov_bin_hf",                       "time_varying", NA,
  "cov_bin_angina",                   "time_varying", NA,
  "cov_bin_dementia",                 "time_varying", NA,
  "cov_bin_cancer",                   "time_varying", NA,
  "cov_bin_hypertension",             "time_varying", NA,
  "cov_bin_depression",               "time_varying", NA,
  "cov_bin_copd",                     "time_varying", NA,
  "cov_bin_liver_disease",            "time_varying", NA,
  "cov_bin_chronic_kidney_disease",   "time_varying", NA,
  "cov_bin_pcos",                     "time_varying", NA,
  "cov_bin_diabetescomp",             "time_varying", NA,
  "cov_cat_bmi_groups",               "time_varying", NA,
  "cov_num_hba1c",                    "time_varying", 3,
  "cov_cat_hba1c_recency",            "time_varying", NA,
  "cov_cat_tc_hdl_ratio",             "time_varying", NA,
  "cov_cat_covid_vax",                "time_varying", NA,
  "cov_num_calendar_time",            "time_varying", 5
)
covariates_fixed <- covariate_forms$var[covariate_forms$type == "fixed"]
covariates_tv <- covariate_forms$var[covariate_forms$type == "time_varying"]

# Formula terms of a set of covariates, e.g. "cov_cat_sex", "ns(cov_num_age_bas, df = 4)" (suffix = "_bas": value at the trial start)
fn_terms <- function(covariates, suffix = "") {
  vars <- paste0(covariates$var, suffix)
  ifelse(is.na(covariates$spline_df), vars, sprintf("ns(%s, df = %s)", vars, covariates$spline_df))
}
# To join terms (single terms, vectors or whole formulas) with " + "
fn_formula <- function(...) paste(c(...), collapse = " + ")

################################################################################
# 1.1 Model formulas (the same for all outcomes)
################################################################################
# Time terms:
# - followup: ns(4) (the hazard changes over follow-up)
# - trial (time since diagnosis of the trial start, 7 values 0..6): linear + squared (SEQTaRget creates trial_sq) - to be discussed
# - calendar time: ns(5) of its trial-start value, in the covariate table.
#   However, NOT included: an interaction of trial-start calendar time with followup (to follow the pandemic waves more closely?) - TBD (probable risk of overfitting)
term_followup <- "ns(followup, df = 4)"

# Baseline terms: everything known at the trial start (trial, fixed covariates, time-varying covariates at the trial start)
terms_baseline <- c("trial", "trial_sq",
                    fn_terms(filter(covariate_forms, type == "fixed")),
                    fn_terms(filter(covariate_forms, type == "time_varying"), suffix = "_bas"))

# Outcome model (and competing event model, SEQTaRget fits it with the same formula):
# treatment at the trial start interacted with follow-up (effect may vary over time, no proportional hazards) + baseline terms
formula_outcome <- fn_formula(paste0("treat_bas * ", term_followup), terms_baseline)

# Treatment weight models (PP only, i.e. probability of starting an antidiabetic drug in the control arm). Stabilised weights:
# - Numerator: followup + baseline terms
# - Denominator: the numerator terms plus the CURRENT values of the time-varying covariates. Current age and current calendar time are left out: each exactly is its trial-start value plus followup, so they add no additional information
formula_weight_numerator <- fn_formula(term_followup, terms_baseline)
formula_weight_denominator <- fn_formula(
  formula_weight_numerator,
  fn_terms(filter(covariate_forms, type == "time_varying", !var %in% c("cov_num_age", "cov_num_calendar_time")))
)

# LTFU (deregistration) weight models, ITT and PP: the treatment weight terms plus the treatment in the previous interval (tx_lag, created by SEQTaRget)
formula_cense_numerator <- fn_formula("tx_lag", formula_weight_numerator)
formula_cense_denominator <- fn_formula("tx_lag", formula_weight_denominator)

################################################################################
# 1.2 Analyses: SEQuential() arguments and SEQopts() options
################################################################################
args_common <- list(
  id.col = "patient_id",
  time.col = "time",
  eligible.col = "eligible",
  treatment.col = "treat",
  outcome.col = "outcome",
  fixed.cols = as.list(covariates_fixed),
  time_varying.cols = as.list(covariates_tv)
)
options_common <- list(
  # outcome and competing event models
  covariates = formula_outcome,
  compevent = "compevent",
  # LTFU: censoring weights
  cense = "cense",
  cense.numerator = formula_cense_numerator,
  cense.denominator = formula_cense_denominator,
  weighted = TRUE,
  weight.preexpansion = FALSE,
  # risks (cumulative incidence) at the risk times
  km.curves = TRUE,
  survival.max = SURVIVAL_MAX,
  risk.times = RISK_TIMES,
  # confidence intervals
  bootstrap = BOOTSTRAP,
  bootstrap.nboot = N_BOOT,
  bootstrap.sample = BOOT_SAMPLE,
  seed = SEED
)
# PP: control arm censored when starting any antidiabetic drug => treatment weights on top of the LTFU weights
options_pp <- c(options_common, list(numerator = formula_weight_numerator, denominator = formula_weight_denominator))

analyses <- list(
  itt    = list(label = "ITT", method = "ITT", options = options_common),
  pp     = list(label = "PP", method = "censoring", options = options_pp),
  # PP sensitivity analysis: weights truncated at the 1st and 99th percentile (as we did in landmark)
  pp_p99 = list(label = "PP, weights truncated at the 1st/99th percentile", method = "censoring",
                options = c(options_pp, list(weight.p99 = TRUE)))
)
analyses <- lapply(analyses, function(a) list(label = a$label, args = c(args_common, list(method = a$method)), options = a$options))

saveRDS(list(outcomes = outcomes, analyses = analyses, covariate_forms = covariate_forms), file.path(out_dir, "spec.rds"))

write_csv(
  tibble(model = c("Outcome and competing event", "Treatment weights: numerator (PP)", "Treatment weights: denominator (PP)",
                   "LTFU weights: numerator", "LTFU weights: denominator"),
                   formula = c(formula_outcome, formula_weight_numerator, formula_weight_denominator,
                   formula_cense_numerator, formula_cense_denominator)),
  file.path(out_dir, "formulas.csv")
)

################################################################################
# 2.0 Data passed to SEQuential(), per outcome: model columns, checked, and counts
################################################################################
# 'HbA1c tests in the 2 years before the interval start' and 'lifestyle advice codes in the 2 years before the interval start':
# Too few distinct values, interval jump in levels have different meanings, overall skewed, so, spline not a good idea, we stick to categories
# Note: missing has been already coded as 0 (see data_process_seqtrials.R); a missing count would stay NA here and stop the input check
fn_prepare_outcome <- function(name, outcome_label, compevent_label) {
  data <- read_feather(here::here("output", "seqtrials", "data", paste0("data_seqtrials_", name, ".arrow"))) %>%
    mutate(
      cov_cat_counthba1c = cut(cov_num_counthba1c, c(-Inf, 0, 1, 2, Inf), labels = c("0", "1", "2", "3 or more")),
      cov_cat_countlifestyle = cut(cov_num_countlifestyle, c(-Inf, 0, 1, Inf), labels = c("0", "1", "2 or more"))
    ) %>%
    select(patient_id, time, eligible, treat, outcome, compevent, cense, all_of(covariates_fixed), all_of(covariates_tv)) %>%
    mutate(across(where(is.factor), droplevels)) %>%
    arrange(patient_id, time)

  # Check the SEQTaRget input rules (fn_seqtarget_helpers.R), stops on failure:
  # a. one row per patient_id × time, time = 0, 1, 2, ... without gaps (SEQTaRget renumbers gaps without warning, which would shift the 30-day grid)
  # b. eligible, treat, outcome, compevent, cense 0/1 without NA; events only on a person's last row, at most one per row
  # c. no NA in any covariate; eligible = 1 only up to time = MAX_TRIAL_TIME
  # d. every level of every categorical covariate occurs in the model rows (weight_eligible = 1) and at the trial starts (eligible = 1): an empty level gives an all-zero column in the model and SEQTaRget's coefficients become NaN
  # weight_eligible = 1 from the person's first eligible trial on: only needed for the level check (the rows before a first eligible trial enter no model with weight.preexpansion = FALSE)
  fn_check_seqtarget_input(
    mutate(data, weight_eligible = as.integer(time >= min(time[eligible == 1L])), .by = patient_id),
    id = "patient_id", time = "time",
    binary_cols = c("eligible", "treat", "outcome", "compevent", "cense"),
    covariate_cols = c(covariates_fixed, covariates_tv),
    max_trial_time = MAX_TRIAL_TIME
  )
  write_feather(data, file.path(out_dir, paste0("input_", name, ".arrow")))

  # Counts before the trial expansion (midpoint 6 rounded at the end)
  trial_starts <- filter(data, eligible == 1L)
  tibble(
    outcome = name,
    check = c(
      "People",
      "Person-intervals (rows)", # one row per person per 30-day interval, not yet expanded into trials
      "Trial starts: treated", "Trial starts: control", # eligible rows by treat, over all 7 trials
      "People with >= 1 treated trial", # each person starts metformin once, so this should equal the treated trial starts
      "People with >= 1 control trial", # compared to the control trial starts: how often people are reused as controls
      paste0("Outcome (", outcome_label, ")"),
      paste0("Competing event (", compevent_label, ")"),
      "LTFU (deregistration)",
      "Control trial starts followed by a drug start (deviation, censored in PP)"
    ),
    n = c(
      n_distinct(data$patient_id), nrow(data),
      sum(trial_starts$treat == 1L), sum(trial_starts$treat == 0L),
      n_distinct(trial_starts$patient_id[trial_starts$treat == 1L]),
      n_distinct(trial_starts$patient_id[trial_starts$treat == 0L]),
      sum(data$outcome), sum(data$compevent), sum(data$cense),
      nrow(fn_deviating_control_trials(data))
    )
  )
}

summary_counts <- bind_rows(Map(fn_prepare_outcome, outcomes$outcome, outcomes$outcome_label, outcomes$compevent_label)) %>%
  mutate(n_midpoint6 = fn_roundmid_any(n, threshold)) %>%
  select(-n)
write_csv(summary_counts, file.path(out_dir, "summary_midpoint6.csv"))

print(paste("SEQTaRget input prepared:", paste(outcomes$outcome, collapse = ", ")))
