################################################################################
# SEQTRIALS PIPELINE - build the person-interval datasets for SEQTaRget (one per outcome)
#
# Input: output/seqtrials/dataset_seqtrials.arrow (one row per person, see dataset_definition_seqtrials.py: fixed variables, first-ever dates, status at each trial start _t0.._t6, time-updated covariates on the 30-day grid _g0.._g31, lab measurement chains _m0.._m20)
# Output: output/seqtrials/data/data_seqtrials_<outcome>.arrow: one row per person per 30-day interval, time = 0, 1, 2, ... (interval i = [diagnosis + 30*i, + 29 days]) - Intervals are fixed 30-day blocks, not calendar months
# The input of SEQTaRget::SEQuential(). SEQTaRget expands the trials itself: every row with eligible = 1 starts a trial (only time 0..6 = trial k, at diagnosis + 30*k).
# For now, we only implement the primary outcome (severe COVID-19). One dataset for each outcome.
#
# Data assembly following ("Data assembly for causal inference from # healthcare databases" preprint; [STEP x] in the comments refers to its steps). 
# Within each row:
#  covariates = latest information at the interval START, or, in the interval with a treatment change, the latest information BEFORE the change (same day = before)
#  treat = treatment during the interval
#  outcome = event during the NEXT interval (shifted one row up), likewise the competing event and loss to follow-up (LTFU)
# Ordering of outcome events: by their exact dates (also within an interval). Ties on the same day: LTFU wins over the competing event, which wins over the outcome ("LTFU > competing event > outcome"). 
# Rows end at the first of them, or before the last fully observed interval before study end
# Eligibility (sequential emulation, as in the manuscript): criteria met before the treatment change if a drug is started in the trial's first interval, otherwise at the trial start.
#
# Based on the landmark PPA scripts (PPA_01_add_intervals.R, PPA_02_add_events.R) and data_process.R (cleaning and categories), see the comments "as in landmark".
#
# 1. Import dates and data, modify dummy data (locally only)
# 2. Person-level dates and interval indices (LTFU, death, first antidiabetic drug)
# 3. [STEP 1-2] Expand to one row per person per 30-day interval
# 4. [STEP 3.1] Treatment per interval and the time of the treatment change
# 5. [STEP 3.2 + 5] Covariates per interval
# 6. Eligibility criteria for each trial (time 0..6): at the trial start, or before the treatment change if a drug is started in the trial's first interval
# 7. [STEP 3.3 + 4 + extensions] Per outcome: shifted outcome, competing event and LTFU, last interval, outcome-specific eligibility, flowchart, checks and save
################################################################################

################################################################################
# 0.0 Import libraries and functions
################################################################################
library('arrow')
library('readr')
library('here')
library('lubridate')
library('dplyr')
library('tidyr')
library('jsonlite')
library('data.table') # rolling join for the lab values (fn_last_measurement)
source(here::here("analysis", "functions", "fn_extract_data.R"))
source(here::here("analysis", "functions", "utility.R"))
source(here::here("analysis", "seqtrials", "functions", "fn_flowchart.R"))
source(here::here("analysis", "seqtrials", "functions", "fn_seqtarget_helpers.R"))
source(here::here("analysis", "seqtrials", "functions", "fn_modify_dummy_data_seqtrials.R"))

################################################################################
# 0.1 Create directories for output
################################################################################
fs::dir_create(here::here("output", "seqtrials", "data"))
fs::dir_create(here::here("output", "seqtrials", "data_description"))

################################################################################
# 0.2 Import dates and define the trial grid (as in dataset_definition_seqtrials.py)
################################################################################
study_dates <- read_json(here::here("output", "seqtrials", "study_dates.json"))
studystart_date <- as.Date(study_dates$studystart_date)
studyend_date <- as.Date(study_dates$studyend_date)
TRIAL_STEP <- 30L # [STEP 1] interval length (days); trial k starts at diagnosis + 30*k days
N_TRIALS <- 7L # trials k = 0, ..., 6 (within 180 days after the diagnosis, as per eligibility criteria)
MAX_TRIAL_TIME <- N_TRIALS - 1L
LOOKBACK_LAB <- 2L * 366L # lab values: most recent within 2 years (as in landmark, as per protocol)
N_LAB_CHAIN <- 20L # lab measurements after the diagnosis in the chain (_m1.._m20). Should be long enough for a 2y max period, but we run a counting check on this
LABS <- c("hba1c", "bmi", "chol", "hdl_chol")

# Redaction threshold
threshold <- 6

################################################################################
# 1.0 Import the data
################################################################################
print("Import the data")
data <- fn_extract_data(file.path("seqtrials", "dataset_seqtrials.arrow"))

################################################################################
# 1.1 Modify dummy data (only when run locally)
################################################################################
if (Sys.getenv("OPENSAFELY_BACKEND") %in% c("", "expectations")) {
  print("Running locally: modify dummy data")
  data <- fn_modify_dummy_data_seqtrials(data, studystart_date, studyend_date,
                                         trial_step = TRIAL_STEP, n_trials = N_TRIALS,
                                         lookback_lab = LOOKBACK_LAB)
}
n_people <- nrow(data)

################################################################################
# 2.0 Person-level dates and interval indices
################################################################################
print("Person-level dates and interval indices")
# Loss to follow-up (LTFU): deregistration = end of the practice registration active on the trial start (cens_date_dereg_t0.._t6; NA = still registered). One date per person
# Practice moves (re-registered with a TPP practice the next day) count as LTFU, as in landmark, but we record how many such cases there are. 
# A deregistration on or after study end is not LTFU.
dereg_cols <- paste0("cens_date_dereg_t", 0:MAX_TRIAL_TIME)
move_cols <- paste0("cens_bin_dereg_move_t", 0:MAX_TRIAL_TIME)
data <- data %>%
  mutate(
    tmp_date_dereg_first = do.call(pmin, c(unname(as.list(pick(all_of(dereg_cols)))), na.rm = TRUE)),
    cens_date_ltfu = if_else(!is.na(tmp_date_dereg_first) & tmp_date_dereg_first < studyend_date &
                               (is.na(out_date_death) | tmp_date_dereg_first < out_date_death),
                             tmp_date_dereg_first, as.Date(NA)),
    cens_bin_ltfu_move = !is.na(cens_date_ltfu) &
      Reduce(`|`, Map(function(d, m) coalesce(d == cens_date_ltfu & m, FALSE),
                      pick(all_of(dereg_cols)), pick(all_of(move_cols)))),
    # Non-COVID-19 death within the study period: competing event for the COVID-19 outcomes (as in landmark)
    out_date_noncoviddeath = if_else(is.na(out_date_covid_death) & !is.na(out_date_death) &
                                       out_date_death <= studyend_date, out_date_death, as.Date(NA)),
    # First antidiabetic drug (metformin incl. combinations or any other class): the only treatment change per person (sustained use assumed, as in landmark)
    tmp_date_antidiab_first = pmin(exp_date_metfin_first, exp_date_sulfo_first, exp_date_dpp4_first,
                                   exp_date_tzd_first, exp_date_sglt2_first, exp_date_glp1_first,
                                   exp_date_megli_first, exp_date_agi_first, exp_date_insulin_first,
                                   na.rm = TRUE),
    # Interval indices
    # Last interval that is fully observed before study end (events are extracted up to study end, inclusive): interval j is complete if diagnosis + 30*j + 29 <= study end.
    # The interval containing study end is only partly observed and is dropped for everyone (incl. its events)
    int_lastfull = as.integer((as.integer(studyend_date - elig_date_t2dm) + 1L) %/% TRIAL_STEP) - 1L,
    int_ltfu = fn_interval_index(cens_date_ltfu, elig_date_t2dm, TRIAL_STEP)
  )

################################################################################
# 3.0 [STEP 1-2] Expand to one row per person per 30-day interval
################################################################################
print("Expand to one row per person per 30-day interval")
# [STEP 1] Interval length 30 days, anchored at the T2DM diagnosis (time 0). 
# With sequential trials, trial k starts at the start of interval k
# Rows 0 ... int_lastfull - 1: the outcome of a row is taken from the NEXT interval, so the last possible row is the one before the last fully observed interval (the partly observed interval containing the study end is not used)
# All rows up to then are created here (also after death or LTFU, needed to assess the eligibility at each trial start).
df_long <- data %>%
  mutate(n_rows = pmax(int_lastfull, 0L)) %>%
  filter(n_rows > 0) %>%
  select(patient_id, elig_date_t2dm, n_rows) %>%
  uncount(n_rows, .id = "time") %>%
  mutate(
    time = time - 1L,
    period_start = elig_date_t2dm + TRIAL_STEP * time,
    period_end = period_start + TRIAL_STEP - 1L,
    k = pmin(time, MAX_TRIAL_TIME) # per-trial (eligibility) variables: _t6 carried forward after trial 6 (but only used at the trial starts 0-6)
  )

## Attach the per-trial (_t0.._t6) and the person-level variables status at each trial start. Only the variables needed for eligibility are renamed elig_*
df_trial <- data %>%
  select(patient_id, matches("_t[0-6]$"), -starts_with("cens_")) %>%
  pivot_longer(-patient_id, names_to = c(".value", "k"), names_pattern = "^(.*)_t([0-6])$") %>%
  mutate(k = as.integer(k)) %>%
  rename(elig_num_age = cov_num_age, elig_bin_registered = cov_bin_registered,
         elig_bin_hosp = cov_bin_hosp, elig_bin_carehome = cov_bin_carehome,
         elig_bin_palliative = cov_bin_palliative, elig_bin_metfin_interaction = cov_bin_metfin_interaction)
## Attach the time-updated covariates on the 30-day grid (_g0.._g31): row`time gets the status at its interval start (grid point i = time)
grid_covariates <- c("cov_cat_smoking_status", "cov_num_consrate", "cov_num_counthba1c", "cov_num_countlifestyle")
df_grid <- data %>%
  select(patient_id, matches(paste0("^(", paste(grid_covariates, collapse = "|"), ")_g[0-9]+$"))) %>%
  mutate(across(starts_with("cov_cat_"), as.character)) %>%
  pivot_longer(-patient_id, names_to = c(".value", "time"), names_pattern = "^(.*)_g([0-9]+)$") %>%
  mutate(time = as.integer(time))
df_person <- data %>%
  select(!matches("_g[0-9]+$|_t[0-6]$|_m[0-9]+$"), -elig_date_t2dm)
df_long <- df_long %>%
  left_join(df_trial, by = c("patient_id", "k")) %>%
  left_join(df_grid, by = c("patient_id", "time")) %>%
  left_join(df_person, by = "patient_id")
rm(df_trial, df_grid, df_person)

################################################################################
# 4.0 [STEP 3.1] Treatment per interval and the time of the treatment change
################################################################################
print("Treatment per interval")
# treat = 1 from the interval in which the first antidiabetic drug is started onwards (sustained use assumed, as in landmark, no stop dates). 
# Together with the eligibility (no prior drug; only metformin MONO started within the trial's first interval counts as treated):
# - treated arm (treat = 1 at the trial start): started metformin mono as the first antidiabetic drug (hence the time of the treatment change = the metformin mono start)
# - control arm (treat = 0 at the trial start): deviates when starting ANY antidiabetic drug, as in landmark (cens_date_antidiab_start_cont). 
df_long <- df_long %>%
  mutate(
    treat = as.integer(!is.na(tmp_date_antidiab_first) & tmp_date_antidiab_first <= period_end),
    bin_treat_change = fn_in_period(tmp_date_antidiab_first, period_start, period_end),
    # [STEP 3.2] reference date of the covariates: the interval start, or, in the interval with the treatment change, the day of the change (covariates on the same day count as before the change, as in landmark), see manuscript rule
    cov_ref_date = if_else(bin_treat_change, tmp_date_antidiab_first, period_start)
  )

################################################################################
# 5.0 [STEP 3.2 + 5] Covariates per interval
################################################################################
print("Covariates per interval")
# [STEP 3.2] Time-varying covariates: latest information on or before cov_ref_date (interval start; or the treatment change in that interval), carried forward from earlier intervals. Exceptions:
# - smoking, consultation rate, HbA1c/lifestyle counts (30-day grid, _g variables): status at the interval START, also in the interval with the treatment change
# [STEP 5] Fixed covariates are the same in all rows; SEQTaRget creates the baseline values (_bas) of the time-varying covariates from each trial's first row.

#### 5.1 Fixed covariates (categories as in landmark data_process.R)
df_long <- df_long %>%
  mutate(
    cov_cat_sex = factor(as.character(cov_cat_sex), levels = c("female", "male")),
    # collapsed as in landmark (too few people in Mixed and Unknown)
    cov_cat_ethnicity = fn_case_when(
      cov_cat_ethnicity == "White" ~ "White",
      cov_cat_ethnicity == "Asian" ~ "Asian",
      cov_cat_ethnicity == "Black" ~ "Black",
      TRUE ~ "Other"
    ),
    cov_bin_healthcare_worker = as.integer(coalesce(cov_bin_healthcare_worker, FALSE)),
    # Prediabetes: compared with the DIAGNOSIS date, not the interval (an HbA1c of 42-47.9 after the diagnosis means well-controlled diabetes, not prediabetes) -> fixed covariate
    cov_bin_prediabetes = as.integer(!is.na(cov_date_prediabetes) & cov_date_prediabetes <= elig_date_t2dm),
    # Area and practice at the T2DM diagnosis
    cov_cat_deprivation_5 = factor(coalesce(as.character(cov_cat_deprivation_5), "Unknown"),
                                   levels = c("1 (most deprived)", "2", "3", "4", "5 (least deprived)", "Unknown")),
    cov_cat_rural_urban = fn_case_when(
      as.character(cov_cat_rural_urban) %in% c("1", "2") ~ "Urban conurbation",
      as.character(cov_cat_rural_urban) %in% c("3", "4") ~ "Urban city or town",
      as.character(cov_cat_rural_urban) %in% c("5", "6", "7", "8") ~ "Rural town or village",
      TRUE ~ "Unknown"
    ),
    # Region: collapsed as in landmark
    cov_cat_region = fn_case_when(
      cov_cat_region == "East" ~ "East",
      cov_cat_region == "London" ~ "London",
      cov_cat_region %in% c("West Midlands", "East Midlands") ~ "Midlands",
      cov_cat_region %in% c("Yorkshire and The Humber", "North East") ~ "North East and Yorkshire",
      cov_cat_region == "North West" ~ "North West",
      cov_cat_region == "South East" ~ "South East",
      cov_cat_region == "South West" ~ "South West",
      TRUE ~ "Unknown"
    ),
    # STP: descriptives only (too many levels for the models)
    cov_cat_stp = factor(coalesce(as.character(cov_cat_stp), "Unknown"))
  )

#### 5.2 Time-updated covariates: age, and the 30-day grid (status at the interval start)
df_long <- df_long %>%
  mutate(
    # Age: exact age at the trial start (elig_num_age) is used for eligibility; as covariate, age at diagnosis plus the elapsed time (keeps increasing after trial 6)
    cov_num_age = first(elig_num_age) + TRIAL_STEP * time / 365.25,
    .by = patient_id
  ) %>%
  mutate(
    # Smoking: unknown (M = no smoking code, or missing) kept as its own level. Note: landmark collapsed it with ever due to low count. Added a check below.
    cov_cat_smoking_status = fn_case_when(
      cov_cat_smoking_status == "S" ~ "Smoker",
      cov_cat_smoking_status == "N" ~ "Never",
      cov_cat_smoking_status == "E" ~ "Ever",
      TRUE ~ "Unknown"
    ),
    across(c(cov_num_consrate, cov_num_counthba1c, cov_num_countlifestyle), ~ coalesce(.x, 0))
  )

#### 5.3 Comorbidities: present if the first-ever date is on or before cov_ref_date
comorbidities <- c("obesity", "ami", "all_stroke", "other_arterial_embolism", "vte", "hf", "angina",
                   "dementia", "cancer", "hypertension", "depression", "copd", "liver_disease",
                   "chronic_kidney_disease", "pcos", "diabetescomp")
for (v in comorbidities) {
  date_v <- df_long[[paste0("cov_date_", v)]]
  df_long[[paste0("cov_bin_", v)]] <- as.integer(!is.na(date_v) & date_v <= df_long$cov_ref_date)
}

#### 5.4 COVID-19 vaccination: number of doses on or before cov_ref_date
vax_cols <- paste0("cov_date_covid_vax_", 1:6)
df_long$cov_num_covid_vax <- as.integer(Reduce(`+`, lapply(vax_cols, function(v) {
  !is.na(df_long[[v]]) & df_long[[v]] <= df_long$cov_ref_date
})))
df_long <- df_long %>%
  mutate(cov_cat_covid_vax = fn_case_when(
    cov_num_covid_vax == 0 ~ "0",
    cov_num_covid_vax == 1 ~ "1",
    cov_num_covid_vax == 2 ~ "2",
    cov_num_covid_vax >= 3 ~ "3 or more"
  ))

#### 5.5 Lab values from the measurement chains: latest valid measurement on or before the reference date
# Lookback: 2 years before the DIAGNOSIS (= trial 0 start), then carried forward without a time limit until the next measurement
# (the rows are shared by all trials, so one rule per row: at trial 0 this is the 2-year lookback of the protocol; at the start of trial k a value may be up to 2 years + 30*k days old).
# Categorical versions are built from these values (incl. the carried-forward ones). Missing only if no measurement since 2 years before the diagnosis.
# All measurements in long format; implausible values removed first (limits as in landmark), so that an implausible value does not hide an earlier valid one
lab_long <- data %>%
  select(patient_id, matches(paste0("^cov_(num|date)_(", paste(LABS, collapse = "|"), ")_m[0-9]+$"))) %>%
  pivot_longer(-patient_id, names_to = c(".value", "lab", "n_m"),
               names_pattern = "^cov_(num|date)_(.*)_m([0-9]+)$") %>%
  rename(value = num) %>%
  filter(!is.na(date), !is.na(value)) %>%
  mutate(value = case_when(
    lab == "hba1c" & (value <= 0 | value > 115) ~ NA_real_,
    lab == "bmi" & (value < 12 | value > 70) ~ NA_real_,
    lab == "chol" & (value < 1.75 | value > 20) ~ NA_real_,
    lab == "hdl_chol" & (value < 0.4 | value > 5) ~ NA_real_,
    TRUE ~ value
  )) %>%
  filter(!is.na(value))
for (lab in LABS) {
  last_value <- fn_last_measurement(df_long$patient_id, df_long$cov_ref_date,
                                    filter(lab_long, .data$lab == !!lab),
                                    earliest_date = df_long$elig_date_t2dm - LOOKBACK_LAB)
  df_long[[paste0("cov_num_", lab)]] <- last_value$value
  df_long[[paste0("cov_date_", lab)]] <- last_value$date
}
# HbA1c for the eligibility criterion, strict 2-year lookback (protocol), assessed as in the data assembly manuscript (sequential emulation): before the treatment change if there is one in the interval, otherwise at the interval start -> reference date = cov_ref_date
last_value <- fn_last_measurement(df_long$patient_id, df_long$cov_ref_date,
                                  filter(lab_long, lab == "hba1c"),
                                  earliest_date = df_long$cov_ref_date - LOOKBACK_LAB)
df_long$elig_num_hba1c <- last_value$value
# The same at the interval START for everyone -> this is only to count the trials gained/lost by the manuscript rule (checks)
last_value <- fn_last_measurement(df_long$patient_id, df_long$period_start,
                                  filter(lab_long, lab == "hba1c"),
                                  earliest_date = df_long$period_start - LOOKBACK_LAB)
df_long$elig_num_hba1c_atstart <- last_value$value
rm(last_value)

df_long <- df_long %>%
  mutate(
    # HbA1c categories, as in landmark
    cov_cat_hba1c = cut(cov_num_hba1c, breaks = c(0, 42, 59, 76, 116), right = FALSE,
                        labels = c("below 42", "42-58", "59-75", "above 75")) %>%
      forcats::fct_na_value_to_level("Unknown"),
    # Time since the last HbA1c
    tmp_days_since_hba1c = as.integer(cov_ref_date - cov_date_hba1c),
    cov_cat_hba1c_recency = fn_case_when(
      tmp_days_since_hba1c <= 30 ~ "0-30 days",
      tmp_days_since_hba1c <= 90 ~ "31-90 days",
      tmp_days_since_hba1c <= 365 ~ "91-365 days",
      tmp_days_since_hba1c > 365 ~ "more than 365 days",
      TRUE ~ "none since 2 years before diagnosis"
    ),
    # Total cholesterol / HDL ratio, as in landmark
    cov_num_tc_hdl_ratio = cov_num_chol / cov_num_hdl_chol,
    cov_cat_tc_hdl_ratio = cut(cov_num_tc_hdl_ratio, breaks = c(1, 3.5, 5.11, 50), right = FALSE,
                               labels = c("below 3.5:1", "3.5:1 to 5:1", "above 5:1")) %>%
      forcats::fct_na_value_to_level("Unknown"),
    # BMI groups: obesity = obesity code or BMI >= 30, as in landmark
    cov_bin_obesity = as.integer(cov_bin_obesity == 1L | coalesce(cov_num_bmi >= 30, FALSE)),
    cov_cat_bmi_groups = fn_case_when(
      cov_bin_obesity == 1L ~ "Obese (>30)",
      cov_num_bmi >= 25 ~ "Overweight (25-29.9)",
      TRUE ~ "Underweight, healthy, or unknown"
    )
  )

#### 5.6 Calendar time at the interval start, in 30-day units since study start (negative before study start). Its baseline value (_bas, created by SEQTaRget) = calendar time of the trial start
# SEQTaRget's own "trial" term is the time since diagnosis, not calendar time.
df_long <- df_long %>%
  mutate(cov_num_calendar_time = as.numeric(period_start - studystart_date) / TRIAL_STEP)

################################################################################
# 6.0 Eligibility criteria for each trial (time 0..6)
################################################################################
# Criteria as in landmark fn_elig_criteria_midpoint6.R, plus the seqtrials-specific criteria. Applied sequentially (flowchart per trial) in section 7, together with
# the outcome-specific criteria (events within the trial's first interval).
# Timing (data assembly manuscript, sequential emulation): eligibility criteria met "before the treatment change within an interval or, in the absence of a treatment change, at the start of each interval". 
# Reference date elig_ref_date = cov_ref_date of the trial's first row: the treatment start if a drug is started in the first interval (treated trials), otherwise the trial start. Applied to all criteria with dates or values: contraindications, prior COVID-19 / Long COVID, HbA1c. Not possible for the status variables (age, registration, hospital, care home, palliative care, interacting drugs): only available on the trial start (_t variables) -> assessed there.
# Drugs: "before" = strictly before the trial start (starting on the trial start day is treatment, as in landmark); a drug before metformin mono within the first interval is covered by the treatment-strategy criteria below.
elig_exclusions_general <- rlang::exprs(
  "Trial start before study start" =
    trial_start < studystart_date,
  "Trial start too close to study end (i.e. the trial's first interval and the next interval are not both fully observed)" =
    k_trial >= int_lastfull,
  "Died on or before the trial start" =
    !is.na(out_date_death) & out_date_death <= trial_start,
  "Deregistered (LTFU) on or before the trial start" =
    !is.na(cens_date_ltfu) & cens_date_ltfu <= trial_start,
  "Age below 18 or above 85 years" =
    is.na(elig_num_age) | elig_num_age < 18 | elig_num_age > 85,
  "Registered with a TPP practice for less than 1 year" =
    !elig_bin_registered,
  "Hospitalised on the trial start" =
    elig_bin_hosp,
  "Care home resident" =
    elig_bin_carehome,
  "Palliative care within 6 months" =
    elig_bin_palliative,
  "Metformin (incl. combinations) before the trial start" =
    !is.na(exp_date_metfin_first) & exp_date_metfin_first < trial_start,
  "Other antidiabetic drug before the trial start" =
    !is.na(tmp_date_antidiab_first) & tmp_date_antidiab_first < trial_start,
  "Metformin allergy" =
    !is.na(cov_date_metfin_allergy_first) & cov_date_metfin_allergy_first <= elig_ref_date,
  "CKD stage 4/5" =
    !is.na(cov_date_ckd45_first) & cov_date_ckd45_first <= elig_ref_date,
  "Advanced decompensated liver cirrhosis" =
    !is.na(cov_date_liver_cirrhosis_first) & cov_date_liver_cirrhosis_first <= elig_ref_date,
  "Drug interacting with metformin within 14 days" =
    elig_bin_metfin_interaction,
  "No HbA1c within 2 years" =
    is.na(elig_num_hba1c),
  "HbA1c above 75 mmol/mol" =
    elig_num_hba1c > 75,
  "Prior COVID-19" =
    !is.na(out_date_covid) & out_date_covid <= elig_ref_date,
  "Prior Long COVID or post-viral fatigue" =
    !is.na(out_date_longcovid_virfat) & out_date_longcovid_virfat <= elig_ref_date,
  # Treatment strategy criteria: metformin mono started within the first interval AS THE FIRST antidiabetic drug = treated (another drug started on the same day or later is allowed); no drug = control.
  # Not eligible for this trial: (i) metformin combo or another drug started within the first interval without metformin mono, (ii) metformin combo or another drug started BEFORE metformin mono within the first interval
  "Started metformin combination or another antidiabetic drug (without metformin mono) within 30 days" =
    !fn_in_period(exp_date_metfin_mono_first, trial_start, trial_start + TRIAL_STEP - 1L) &
    fn_in_period(tmp_date_antidiab_first, trial_start, trial_start + TRIAL_STEP - 1L),
  "Started metformin combination or another antidiabetic drug before metformin mono within 30 days" =
    fn_in_period(tmp_date_antidiab_first, trial_start, trial_start + TRIAL_STEP - 1L) &
    !coalesce(exp_date_metfin_mono_first == tmp_date_antidiab_first, FALSE)
)

################################################################################
# 7.0 [STEP 3.3 + 4 + extensions] Per outcome: events, last interval, eligibility, save
################################################################################
covariates_fixed <- c("cov_cat_sex", "cov_cat_ethnicity", "cov_bin_healthcare_worker", "cov_bin_prediabetes",
                      "cov_cat_deprivation_5", "cov_cat_rural_urban", "cov_cat_region")
covariates_tv <- c("cov_num_age", "cov_cat_smoking_status", "cov_num_consrate", "cov_num_counthba1c", "cov_num_countlifestyle",
                   # obesity only via the BMI groups ("Obese" = cov_bin_obesity; both would be collinear), as in landmark
                   paste0("cov_bin_", setdiff(comorbidities, "obesity")), "cov_cat_bmi_groups",
                   # HbA1c continuous; categories kept for descriptives
                   "cov_num_hba1c", "cov_cat_hba1c_recency", "cov_cat_tc_hdl_ratio",
                   "cov_cat_covid_vax", "cov_num_calendar_time")

# Build, check and save the dataset of one outcome. Returns the flowchart and checks.
# outcome_date / compevent_date: names of the person-level date columns in `data`
fn_build_outcome_dataset <- function(name, outcome_date, compevent_date, outcome_label, compevent_label) {
  print(paste("Outcome:", name))

  ## Person-level interval indices of the events (NA = no event)
  person <- data %>%
    transmute(patient_id, int_lastfull,
              date_ltfu = cens_date_ltfu,
              date_outcome = .data[[outcome_date]],
              date_compevent = .data[[compevent_date]],
              int_ltfu,
              int_outcome = fn_interval_index(date_outcome, elig_date_t2dm, TRIAL_STEP),
              int_compevent = fn_interval_index(date_compevent, elig_date_t2dm, TRIAL_STEP))

  ## Eligibility at each trial start, applied sequentially (flowchart per trial)
  # Outcome-specific criteria (events in the trial's first interval, [STEP 2]): people with the outcome in the first interval are not eligible; likewise LTFU and the competing event in the first interval (no information in the trial's first row). If several occur in the first interval, the flowchart counts the person under the first criterion listed.
  elig_exclusions <- c(
    elig_exclusions_general,
    rlang::exprs(
      "LTFU within the first interval" =
        !is.na(int_ltfu) & int_ltfu == k_trial,
      !!paste0(compevent_label, " (competing event) within the first interval") :=
        !is.na(int_compevent) & int_compevent == k_trial,
      !!paste0(outcome_label, " (outcome) within the first interval") :=
        !is.na(int_outcome) & int_outcome == k_trial
    )
  )
  people <- data %>% select(patient_id, elig_date_t2dm) %>%
    left_join(select(person, patient_id, int_outcome, int_compevent), by = "patient_id")
  eligible_rows <- list()
  flowchart <- list()
  # Checks of the eligibility timing (manuscript rule: before the treatment change if there is one in the first interval, otherwise at the trial start),
  # compared with the other rule (everything at the trial start):
  # - treated trials GAINED: eligible only under the manuscript rule (e.g. HbA1c missing/>75 at the trial start, valid HbA1c <= 75 just before the metformin start)
  # - treated trials EXCLUDED: eligible only under the previous rule (a criterion met after the trial start, on or before the metformin start)
  # - control trials: identical under both rules by construction (reference date = trial start)
  # - eligible control trials with a criterion met later within the first interval (not used for controls, informative only)
  crit_after_start <- c("metfin_allergy", "ckd45", "liver_cirrhosis", "covid", "longcovid_virfat")
  n_within_first_controls <- setNames(integer(length(crit_after_start)), crit_after_start)
  n_gained <- c(treated = 0L, control = 0L)
  n_lost <- c(treated = 0L, control = 0L)
  n_new_hba1c_before_start <- 0L
  for (k_trial in 0:MAX_TRIAL_TIME) {
    df_trial_k <- people %>%
      mutate(trial_start = elig_date_t2dm + TRIAL_STEP * k_trial, k_trial = k_trial) %>%
      left_join(df_long %>% filter(time == k_trial) %>% select(-elig_date_t2dm), by = "patient_id") %>%
      left_join(select(data, patient_id, int_lastfull_p = int_lastfull), by = "patient_id") %>%
      mutate(int_lastfull = coalesce(int_lastfull, int_lastfull_p),
             # eligibility reference date (manuscript rule): treatment start if a drug is started in the first interval, otherwise the trial start
             elig_ref_date = cov_ref_date)
    elig <- fn_apply_exclusions(df_trial_k, elig_exclusions, group = paste("Trial", k_trial))
    # Check: the same criteria with everything assessed at the trial start (other rule)
    elig_atstart <- fn_apply_exclusions(mutate(df_trial_k, elig_ref_date = trial_start, elig_num_hba1c = elig_num_hba1c_atstart),
                                        elig_exclusions, group = "check")$data
    e <- elig$data
    for (arm in c("treated", "control")) {
      tr <- if (arm == "treated") 1L else 0L
      ids_new <- e$patient_id[e$treat == tr]
      ids_old <- elig_atstart$patient_id[elig_atstart$treat == tr]
      n_gained[arm] <- n_gained[arm] + length(setdiff(ids_new, ids_old))
      n_lost[arm] <- n_lost[arm] + length(setdiff(ids_old, ids_new))
    }
    crit_dates <- list(metfin_allergy = e$cov_date_metfin_allergy_first, ckd45 = e$cov_date_ckd45_first,
                       liver_cirrhosis = e$cov_date_liver_cirrhosis_first, covid = e$out_date_covid,
                       longcovid_virfat = e$out_date_longcovid_virfat)
    for (crit in crit_after_start) {
      x <- crit_dates[[crit]]
      n_within_first_controls[crit] <- n_within_first_controls[crit] +
        sum(e$treat == 0L & !is.na(x) & x > e$trial_start & x <= e$trial_start + TRIAL_STEP - 1L)
    }
    # Treated trials with a NEW HbA1c between the trial start and the metformin start
    n_new_hba1c_before_start <- n_new_hba1c_before_start +
      sum(e$treat == 1L & !is.na(e$cov_date_hba1c) & e$cov_date_hba1c > e$trial_start)
    eligible_rows[[k_trial + 1]] <- tibble(patient_id = elig$data$patient_id, time = k_trial)
    flowchart[[k_trial + 1]] <- bind_rows(
      tibble(group = paste("Trial", k_trial), criterion = "People in the dataset",
             n_excluded = NA_integer_, n_remaining = nrow(df_trial_k)),
      elig$flowchart,
      tibble(group = paste("Trial", k_trial),
             criterion = c("Eligible: treated (metformin mono)", "Eligible: control (no antidiabetic drug)"),
             n_excluded = NA_integer_,
             n_remaining = c(sum(elig$data$treat == 1L), sum(elig$data$treat == 0L)))
    )
  }
  eligible_rows <- bind_rows(eligible_rows)

  ## [STEP 3.3 + 4] Shifted events and last interval; restrict to people eligible for >= 1 trial
  ids_eligible <- unique(eligible_rows$patient_id)
  df_out <- df_long %>%
    filter(patient_id %in% ids_eligible) %>%
    fn_add_shifted_events(person) %>%
    left_join(eligible_rows %>% mutate(eligible = 1L), by = c("patient_id", "time")) %>%
    mutate(eligible = coalesce(eligible, 0L)) %>%
    # Rows for the weight models (SEQTaRget weight.eligible_cols: 1 from the person's first eligible trial start onward, 0 before.
    mutate(weight_eligible = as.integer(time >= min(time[eligible == 1L])), .by = patient_id) %>%
    # A missing HbA1c (NA, category "Unknown", recency "none") only occurs on rows before any eligible trial starts ("padding rows"): eligibility requires an HbA1c, which is then carried forward.
    # Padding rows cannot be NA (SEQTaRget stops on NA), and an "Unknown" level would create an all-zero design column in every model (R builds one column per LEVEL of the whole dataset, not per row used) -> SEQTaRget coefficients NaN. So on padding rows with a missing HbA1c only, the HbA1c columns take the values of the person's first eligible trial. These rows never enter a model (outcome model: trials start at eligible rows. weights: weight.preexpansion = FALSE, or weight.eligible_cols = weight_eligible)
    mutate(tmp_fill_hba1c = weight_eligible == 0L & is.na(cov_num_hba1c),
           cov_cat_hba1c_recency = if_else(tmp_fill_hba1c, cov_cat_hba1c_recency[eligible == 1L][1], cov_cat_hba1c_recency),
           cov_cat_hba1c = if_else(tmp_fill_hba1c, cov_cat_hba1c[eligible == 1L][1], cov_cat_hba1c),
           cov_num_hba1c = if_else(tmp_fill_hba1c, cov_num_hba1c[eligible == 1L][1], cov_num_hba1c),
           .by = patient_id) %>%
    select(-tmp_fill_hba1c) %>%
    mutate(across(where(is.factor), droplevels))
  if (sum(df_out$eligible) != nrow(eligible_rows)) stop("Eligible trial starts without a row (", name, ")")

  df_out <- df_out %>%
    select(patient_id, time, eligible, treat, outcome, compevent, cense, weight_eligible,
           all_of(covariates_fixed), all_of(covariates_tv),
           # not for the models: HbA1c categories, numeric lab values (with NA), number of vaccine doses, STP, dates
           cov_cat_hba1c, cov_num_bmi, cov_num_chol, cov_num_hdl_chol, cov_num_tc_hdl_ratio, cov_num_covid_vax, cov_bin_obesity,
           cov_cat_stp, elig_date_t2dm, period_start, period_end, cov_ref_date) %>%
    arrange(patient_id, time)

  fn_check_seqtarget_input(df_out, id = "patient_id", time = "time",
                           binary_cols = c("eligible", "treat", "outcome", "compevent", "cense", "weight_eligible"),
                           covariate_cols = c(covariates_fixed, covariates_tv),
                           max_trial_time = MAX_TRIAL_TIME)
  write_feather(df_out, here::here("output", "seqtrials", "data", paste0("data_seqtrials_", name, ".arrow")))

  ## Flowchart per trial, midpoint-6 rounded (for release)
  flowchart_midpoint6 <- bind_rows(lapply(flowchart, function(f) {
    elig_part <- fn_round_flowchart(filter(f, !grepl("^Eligible:", criterion)), threshold)
    arm_part <- filter(f, grepl("^Eligible:", criterion)) %>%
      mutate(n_remaining_midpoint6 = fn_roundmid_any(n_remaining, threshold), n_excluded_midpoint6 = NA)
    bind_rows(elig_part, arm_part)
  })) %>%
    select(group, criterion, n_excluded_midpoint6, n_remaining_midpoint6)
  write_csv(flowchart_midpoint6, here::here("output", "seqtrials", "data_description",
                                            paste0("flowchart_trials_", name, "_midpoint6.csv")))

  ## Outcome-specific checks: events, and events in the same interval resolved by their dates
  person_elig <- person %>% filter(patient_id %in% ids_eligible)
  same_int <- function(a, b) coalesce(a == b, FALSE)
  # Baseline HbA1c category by arm at the trial starts (latest before the treatment change; <= 75 in both arms by the eligibility rule)
  hba1c_cat <- function(x) as.character(cut(x, breaks = c(0, 42, 59, 76, 116), right = FALSE,
                                            labels = c("below 42", "42-58", "59-75", "above 75")))
  starts <- df_out %>% filter(eligible == 1L) %>%
    mutate(arm = if_else(treat == 1L, "treated", "control"))
  hba1c_by_arm <- count(starts, arm, cat = hba1c_cat(cov_num_hba1c)) %>%
    mutate(check = paste0(name, ": Trial starts, baseline HbA1c (latest before the treatment change), ", arm, ": ", cat)) %>%
    select(check, n)
  tibble(
    check = paste0(name, ": ", c(
      "People eligible for at least one trial",
      "Person-intervals of these people",
      "Trials (eligible person-intervals)",
      "Outcome rows (outcome = 1)",
      "Competing event rows (compevent = 1)",
      "Censoring rows (cense = 1, LTFU)",
      "Outcome and LTFU in the same interval: outcome first (outcome)",
      "Outcome and LTFU in the same interval: LTFU first or same day (censored)",
      "Outcome and competing event in the same interval: outcome first (outcome)",
      "Outcome and competing event in the same interval: competing event first or same day (competing event)",
      "Trials excluded (all trials summed): metformin combo or another drug started before metformin mono within the first interval (treated in landmark)",
      paste0("Eligibility before the treatment change (manuscript) vs at the trial start: trials GAINED, ", names(n_gained)),
      paste0("Eligibility before the treatment change (manuscript) vs at the trial start: trials EXCLUDED, ", names(n_lost)),
      paste0("Eligible control trials: criterion met after the trial start, within the first interval (not used for controls): ", names(n_within_first_controls)),
      "Eligible treated trials: new HbA1c between the trial start and the metformin start (baseline HbA1c later than the controls')"
    )),
    n = c(
      length(ids_eligible), nrow(df_out), sum(df_out$eligible),
      sum(df_out$outcome), sum(df_out$compevent), sum(df_out$cense),
      with(person_elig, sum(same_int(int_outcome, int_ltfu) & date_outcome < date_ltfu)),
      with(person_elig, sum(same_int(int_outcome, int_ltfu) & date_ltfu <= date_outcome)),
      with(person_elig, sum(same_int(int_outcome, int_compevent) & date_outcome < date_compevent)),
      with(person_elig, sum(same_int(int_outcome, int_compevent) & date_compevent <= date_outcome)),
      sum(bind_rows(flowchart) %>%
            filter(criterion == "Started metformin combination or another antidiabetic drug before metformin mono within 30 days") %>%
            pull(n_excluded)),
      unname(n_gained),
      unname(n_lost),
      unname(n_within_first_controls),
      n_new_hba1c_before_start
    )
  ) %>%
    bind_rows(hba1c_by_arm)
}

## Primary outcome: severe COVID-19 (COVID-19 hospitalisation or COVID-19 death)
## competing event: non-COVID-19 death
checks_severecovid <- fn_build_outcome_dataset(
  name = "severecovid",
  outcome_date = "out_date_severecovid",
  compevent_date = "out_date_noncoviddeath",
  outcome_label = "Severe COVID-19",
  compevent_label = "Non-COVID-19 death"
)
# Secondary outcomes, positive and negative controls: to be added (one dataset each) -> for later

################################################################################
# 8.0 General checks, midpoint-6 rounded (for release)
################################################################################
checks <- bind_rows(
  tibble(
    check = c(
      "People in the dataset",
      "People without any row (fewer than 2 fully observed 30-day intervals between diagnosis, i.e. first trial start, and study end)",
      "LTFU (deregistration before death and study end)",
      "of which practice moves (re-registered the next day)",
      "COVID-19 vaccine dose 5 recorded",
      "COVID-19 vaccine dose 6 recorded (expected ~0)",
      "Smoking status unknown at the T2DM diagnosis",
      paste0("More than ", N_LAB_CHAIN, " measurements after diagnosis (chain truncated): ", LABS)
    ),
    n = c(
      n_people,
      sum(data$int_lastfull <= 0),
      sum(!is.na(data$cens_date_ltfu)),
      sum(data$cens_bin_ltfu_move),
      sum(!is.na(data$cov_date_covid_vax_5)),
      sum(!is.na(data$cov_date_covid_vax_6)),
      sum(is.na(data$cov_cat_smoking_status_g0) | as.character(data$cov_cat_smoking_status_g0) == "M"),
      sapply(LABS, function(lab) sum(coalesce(data[[paste0("cov_num_", lab, "_count")]], 0) > N_LAB_CHAIN))
    )
  ),
  checks_severecovid
) %>%
  mutate(n_midpoint6 = fn_roundmid_any(n, threshold)) %>%
  select(check, n_midpoint6)
write_csv(checks, here::here("output", "seqtrials", "data_description", "checks_seqtrials_midpoint6.csv"))
print(checks, n = Inf, width = Inf)
