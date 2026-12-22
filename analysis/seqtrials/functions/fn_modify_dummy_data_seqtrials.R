################################################################################
# SEQTRIALS PIPELINE ONLY (not used by the landmark pipeline)
# Modify the DUMMY data of the seqtrials main dataset (only run locally, never on real data). The ehrQL dummy data are random and inconsistent (e.g. no lab values, metformin starts in 1913, outcomes after death), so (almost) nobody would be eligible for any trial. This function:
# - resamples the people to n rows (new patient_id)
# - makes all variables plausible and consistent with each other
# - adds edge cases that the processing must handle, e.g.
#   * metformin started on the trial start day, metformin combo, other drugs, prior metformin
#   * deregistration (some practice moves), death on the same day as the deregistration, outcomes in the same period as death or deregistration
#   * implausible lab values, HbA1c > 75, missing HbA1c
#   * people aged > 85, care home, hospitalised, not registered at trial start
#   * varying numbers of lab measurements, a few people with more than 20 (chain truncation check)
#
# The whole file is ONE function. Its sections: 
# - helper functions
# - person-level variables (incl. drugs, vaccination, comorbidities)
# - outcomes
# - per-trial variables (_t0.._t6, incl. deregistration), area/practice at diagnosis, the negative control and the time-updated covariates on the 30-day grid (_g)
# - edge cases for the ordering of events
# - lab measurement chains
#
################################################################################
fn_modify_dummy_data_seqtrials <- function(data, studystart_date, studyend_date,
                                           trial_step = 30L, n_trials = 7L,
                                           lookback_lab = 2L * 366L, n = 3000L) {
  set.seed(4711)
  window_start <- studystart_date - trial_step * (n_trials - 1L)
  n_grid <- as.integer(studyend_date - window_start) %/% trial_step + 1L

  ##############################################################################
  # Helper functions (used throughout this function)
  ##############################################################################
  # random date between from and to (both inclusive)
  rdate <- function(from, to) from + floor(runif(length(from)) * (as.integer(to - from) + 1))
  # keep a date with probability p, otherwise NA
  maybe <- function(p, dates) if_else(runif(length(dates)) < p, dates, as.Date(NA))
  na_date <- as.Date(rep(NA, n))

  d <- data[sample(nrow(data), n, replace = TRUE), , drop = FALSE]
  d$patient_id <- seq_len(n)

  ##############################################################################
  # Person-level variables
  ##############################################################################
  diag <- rdate(rep(window_start, n), rep(studyend_date - 30, n))
  d$elig_date_t2dm <- diag
  d$cov_cat_sex <- factor(sample(c("female", "male"), n, replace = TRUE))
  d$cov_cat_ethnicity <- factor(sample(c("White", "Asian", "Black", "Mixed", "Other", "Unknown"), n,
                                       replace = TRUE, prob = c(0.7, 0.12, 0.05, 0.03, 0.04, 0.06)))
  d$cov_bin_healthcare_worker <- runif(n) < 0.05

  ## Death (all causes; COVID-19 deaths are added with the outcomes below)
  d$out_date_death <- maybe(0.06, diag + sample(0:900, n, replace = TRUE))

  ## Antidiabetic drugs: mutually exclusive scenarios
  scenario <- sample(c("prior_metfin", "mono", "combo", "other", "none"), n, replace = TRUE,
                     prob = c(0.03, 0.40, 0.04, 0.08, 0.45))
  # metformin mono start: half within the first 30 days (incl. the diagnosis day), the rest later
  mono_offset <- if_else(runif(n) < 0.5, sample(0:29, n, replace = TRUE), sample(30:700, n, replace = TRUE))
  for (v in c("exp_date_metfin_first", "exp_date_metfin_mono_first", "exp_date_sulfo_first",
              "exp_date_dpp4_first", "exp_date_tzd_first", "exp_date_sglt2_first", "exp_date_glp1_first",
              "exp_date_megli_first", "exp_date_agi_first", "exp_date_insulin_first")) d[[v]] <- na_date
  prior <- scenario == "prior_metfin"
  d$exp_date_metfin_first[prior] <- diag[prior] - sample(1:2000, sum(prior), replace = TRUE)
  d$exp_date_metfin_mono_first[prior] <- d$exp_date_metfin_first[prior]
  mono <- scenario == "mono"
  d$exp_date_metfin_first[mono] <- diag[mono] + mono_offset[mono]
  d$exp_date_metfin_mono_first[mono] <- d$exp_date_metfin_first[mono]
  # some mono starters add an SGLT2 inhibitor later (not a deviation: the treated arm stays treated)
  add_sglt2 <- mono & runif(n) < 0.1
  d$exp_date_sglt2_first[add_sglt2] <- d$exp_date_metfin_first[add_sglt2] + sample(60:300, sum(add_sglt2), replace = TRUE)
  combo <- scenario == "combo" # metformin + DPP4 in one product: sets metformin (any) and DPP4, not mono
  d$exp_date_metfin_first[combo] <- diag[combo] + sample(0:400, sum(combo), replace = TRUE)
  d$exp_date_dpp4_first[combo] <- d$exp_date_metfin_first[combo]
  # some combo starters switch to metformin mono a few days later (combo first: excluded from that trial)
  combo_then_mono <- combo & runif(n) < 0.3
  d$exp_date_metfin_mono_first[combo_then_mono] <- d$exp_date_metfin_first[combo_then_mono] + sample(1:25, sum(combo_then_mono), replace = TRUE)
  # some mono starters start a sulfonylurea on the same day (mono first incl. same-day ties: treated)
  mono_sulfo_same_day <- mono & runif(n) < 0.05
  d$exp_date_sulfo_first[mono_sulfo_same_day] <- d$exp_date_metfin_first[mono_sulfo_same_day]
  other <- scenario == "other"
  other_class <- sample(c("exp_date_sulfo_first", "exp_date_sglt2_first", "exp_date_dpp4_first", "exp_date_insulin_first"),
                        n, replace = TRUE)
  for (v in unique(other_class)) {
    idx <- other & other_class == v
    d[[v]][idx] <- diag[idx] + sample(0:600, sum(idx), replace = TRUE)
  }
  # controls who start metformin mono later (deviation in the control arm)
  late_mono <- scenario == "none" & runif(n) < 0.15
  d$exp_date_metfin_first[late_mono] <- diag[late_mono] + sample(100:800, sum(late_mono), replace = TRUE)
  d$exp_date_metfin_mono_first[late_mono] <- d$exp_date_metfin_first[late_mono]

  ## Contraindications (first-ever dates)
  d$cov_date_metfin_allergy_first <- maybe(0.01, diag + sample(-500:600, n, replace = TRUE))
  d$cov_date_ckd45_first <- maybe(0.02, diag + sample(-1000:600, n, replace = TRUE))
  d$cov_date_liver_cirrhosis_first <- maybe(0.01, diag + sample(-1000:600, n, replace = TRUE))

  ## Comorbidities (first-ever dates, before or after diagnosis)
  for (v in c("cov_date_obesity", "cov_date_ami", "cov_date_all_stroke", "cov_date_other_arterial_embolism",
              "cov_date_vte", "cov_date_hf", "cov_date_angina", "cov_date_dementia", "cov_date_cancer",
              "cov_date_hypertension", "cov_date_depression", "cov_date_copd", "cov_date_liver_disease",
              "cov_date_chronic_kidney_disease", "cov_date_pcos", "cov_date_diabetescomp")) {
    d[[v]] <- maybe(0.15, diag + sample(-3000:700, n, replace = TRUE))
  }
  # prediabetes: mostly before diagnosis, a few after (HbA1c 42-47.9 after diagnosis = controlled diabetes)
  d$cov_date_prediabetes <- maybe(0.35, diag + sample(c(-2000:-1, 1:300), n, replace = TRUE,
                                                      prob = c(rep(0.9 / 2000, 2000), rep(0.1 / 300, 300))))

  ## COVID-19 vaccination (doses >= 14 days apart, from 2020-12-07)
  vax1 <- maybe(0.85, rdate(rep(as.Date("2020-12-08"), n), rep(as.Date("2021-05-31"), n)))
  vax2 <- if_else(runif(n) < 0.95, vax1 + sample(56:84, n, replace = TRUE), as.Date(NA))
  vax3 <- if_else(runif(n) < 0.7, pmax(vax2 + 90, as.Date("2021-09-15") + sample(0:120, n, replace = TRUE)), as.Date(NA))
  vax4 <- if_else(runif(n) < 0.03, vax3 + sample(30:60, n, replace = TRUE), as.Date(NA))
  vax5 <- if_else(runif(n) < 0.3, vax4 + sample(14:40, n, replace = TRUE), as.Date(NA))
  vax <- list(vax1, vax2, vax3, vax4, vax5, na_date)
  for (j in 1:6) d[[paste0("cov_date_covid_vax_", j)]] <- if_else(!is.na(vax[[j]]) & vax[[j]] <= studyend_date, vax[[j]], as.Date(NA))

  ##############################################################################
  # Outcomes (first dates between study start and study end)
  ##############################################################################
  covid <- maybe(0.25, rdate(rep(studystart_date, n), rep(studyend_date, n)))
  covid_hosp <- if_else(runif(n) < 0.2, covid + sample(0:10, n, replace = TRUE), as.Date(NA))
  covid_death <- if_else(runif(n) < 0.2, covid_hosp + sample(0:20, n, replace = TRUE), as.Date(NA))
  covid_death[!is.na(covid_death) & covid_death > studyend_date] <- NA
  # no COVID-19 events after an earlier non-COVID death; COVID-19 deaths override the death date
  died_before <- !is.na(d$out_date_death) & !is.na(covid) & d$out_date_death < covid
  covid[died_before] <- NA; covid_hosp[died_before] <- NA; covid_death[died_before] <- NA
  d$out_date_death <- if_else(!is.na(covid_death), covid_death, d$out_date_death)
  covid_hosp[!is.na(covid_hosp) & covid_hosp > studyend_date] <- NA
  d$out_date_covid_hosp <- covid_hosp
  d$out_date_covid_hes <- covid_hosp
  d$out_date_covid_emergency <- na_date
  d$out_date_covid_death <- covid_death
  d$out_date_severecovid <- pmin(covid_hosp, covid_death, na.rm = TRUE)
  d$out_date_covid <- pmin(covid, covid_hosp, covid_death, na.rm = TRUE)
  longcovid <- if_else(runif(n) < 0.15, covid + sample(60:300, n, replace = TRUE), as.Date(NA))
  longcovid[!is.na(longcovid) & (longcovid > studyend_date |
                                   (!is.na(d$out_date_death) & longcovid > d$out_date_death))] <- NA
  d$out_date_longcovid <- longcovid
  d$out_date_longcovid_sec_care <- na_date
  d$out_date_virfat <- na_date
  d$out_date_longcovid_virfat <- longcovid

  ##############################################################################
  # Per-trial variables (_t0 ... _t6), incl. deregistration
  ##############################################################################
  age0 <- sample(20:90, n, replace = TRUE)
  age_frac <- runif(n)
  dereg <- maybe(0.06, diag + sample(1:900, n, replace = TRUE))
  # edge case: death on the same day as the deregistration (death wins)
  same_day <- !is.na(dereg) & is.na(d$out_date_covid_death) & runif(n) < 0.1
  d$out_date_death[same_day] <- dereg[same_day]
  move <- !is.na(dereg) & runif(n) < 0.2
  deprivation <- sample(c("1 (most deprived)", "2", "3", "4", "5 (least deprived)"), n, replace = TRUE)
  rural_urban <- sample(1:8, n, replace = TRUE)
  stp <- sample(sprintf("E540000%02d", 1:42), n, replace = TRUE)
  region <- sample(c("North East", "North West", "Yorkshire and The Humber", "East Midlands", "West Midlands",
                     "East", "London", "South East", "South West"), n, replace = TRUE)
  ## Area and practice at the T2DM diagnosis (fixed)
  d$cov_cat_deprivation_5 <- factor(if_else(runif(n) < 0.01, "Unknown", deprivation))
  d$cov_cat_rural_urban <- if_else(runif(n) < 0.01, NA_integer_, rural_urban)
  d$cov_cat_stp <- factor(stp)
  d$cov_cat_region <- factor(if_else(runif(n) < 0.01, NA_character_, region))
  for (k in 0:(n_trials - 1L)) {
    t_k <- diag + trial_step * k
    registered_at_tk <- is.na(dereg) | dereg >= t_k
    d[[paste0("cov_num_age_t", k)]] <- age0 + floor(age_frac + trial_step * k / 365.25)
    d[[paste0("cov_bin_registered_t", k)]] <- registered_at_tk & runif(n) > 0.02
    d[[paste0("cov_bin_hosp_t", k)]] <- runif(n) < 0.01
    d[[paste0("cov_bin_carehome_t", k)]] <- runif(n) < 0.01
    d[[paste0("cov_bin_palliative_t", k)]] <- runif(n) < 0.005
    d[[paste0("cov_bin_metfin_interaction_t", k)]] <- runif(n) < 0.01
    # registration active on the trial start ends at the deregistration date (NA = still registered)
    d[[paste0("cens_date_dereg_t", k)]] <- if_else(registered_at_tk, dereg, as.Date(NA))
    d[[paste0("cens_bin_dereg_move_t", k)]] <- registered_at_tk & move
  }

  ## Diabetes-related death (after the death date edits above): a third of the deaths in the study period
  dm_death <- !is.na(d$out_date_death) & d$out_date_death >= studystart_date &
    d$out_date_death <= studyend_date & runif(n) < 0.3
  d$out_date_dm_death <- if_else(dm_death, d$out_date_death, as.Date(NA))

  ## Fracture (negative control) per 30-day period
  for (i in 0:(n_grid - 1L)) {
    start <- diag + trial_step * i
    d[[paste0("out_date_fracture_g", i)]] <- maybe(0.004, start + sample(0:(trial_step - 1L), n, replace = TRUE))
  }

  ## Time-updated covariates on the 30-day grid (status at each interval start)
  smoking <- sample(c("S", "E", "N", "M"), n, replace = TRUE, prob = c(0.2, 0.4, 0.35, 0.05))
  consrate <- rpois(n, 6)
  counthba1c <- rpois(n, 1)
  countlifestyle <- rpois(n, 1)
  for (i in 0:(n_grid - 1L)) {
    quit <- smoking == "S" & runif(n) < 0.01
    smoking[quit] <- "E"
    recorded <- smoking == "M" & runif(n) < 0.03
    smoking[recorded] <- sample(c("S", "E", "N"), sum(recorded), replace = TRUE)
    consrate <- pmin(pmax(consrate + sample(-1:1, n, replace = TRUE), 0L), 365L)
    counthba1c <- pmax(counthba1c + rbinom(n, 1, 0.12) - rbinom(n, 1, 0.04), 0L)
    countlifestyle <- pmax(countlifestyle + rbinom(n, 1, 0.05) - rbinom(n, 1, 0.04), 0L)
    d[[paste0("cov_cat_smoking_status_g", i)]] <- smoking
    d[[paste0("cov_num_consrate_g", i)]] <- consrate
    d[[paste0("cov_num_counthba1c_g", i)]] <- counthba1c
    d[[paste0("cov_num_countlifestyle_g", i)]] <- countlifestyle
  }

  ##############################################################################
  # Edge cases for the ordering of events within an interval: events are ordered by date, and on the same day LTFU wins over the competing event, which wins over the outcome ("LTFU > competing event > outcome")
  ##############################################################################
  # deregistration a few days after a severe COVID-19 event (often in the same 30-day interval)
  idx <- which(!is.na(d$out_date_severecovid) & is.na(d$out_date_covid_death))
  idx <- idx[runif(length(idx)) < 0.15]
  for (k in 0:(n_trials - 1L)) {
    d[[paste0("cens_date_dereg_t", k)]][idx] <- if_else(d$out_date_severecovid[idx] + 3 >= diag[idx] + trial_step * k,
                                                       d$out_date_severecovid[idx] + 3, as.Date(NA))
  }
  # non-COVID-19 death a few days after a COVID-19 hospitalisation
  idx <- which(!is.na(d$out_date_covid_hosp) & is.na(d$out_date_covid_death) & is.na(d$out_date_death))
  idx <- idx[runif(length(idx)) < 0.15]
  d$out_date_death[idx] <- d$out_date_covid_hosp[idx] + 5
  # deregistration after death (registration ends at death: NOT loss to follow-up)
  idx <- which(!is.na(d$out_date_death) & is.na(d$cens_date_dereg_t0))
  idx <- idx[runif(length(idx)) < 0.5]
  for (k in 0:(n_trials - 1L)) {
    active <- d$out_date_death[idx] >= diag[idx] + trial_step * k
    d[[paste0("cens_date_dereg_t", k)]][idx] <- if_else(active, d$out_date_death[idx] + 2, as.Date(NA))
  }

  ##############################################################################
  # Lab measurements as a chain (as in the dataset definition): _m0 = most recent on or before the diagnosis within 2 years; _m1.._m20 = measurements after the diagnosis up to study end (strictly increasing dates); _count = number after the diagnosis
  ##############################################################################
  n_meas <- 10L
  meas <- tibble(
    patient_id = rep(d$patient_id, each = n_meas),
    first_date = rep(diag - sample(0:14, n, replace = TRUE), each = n_meas),
    gap = rep(c(0L, rep(NA_integer_, n_meas - 1L)), n)
  ) %>%
    mutate(gap = if_else(is.na(gap), sample(60:240, n(), replace = TRUE), gap)) %>%
    group_by(patient_id) %>%
    mutate(date = first_date + cumsum(gap)) %>%
    ungroup() %>%
    mutate(
      on_metfin = rep(d$exp_date_metfin_first, each = n_meas),
      hba1c = round(rep(rnorm(n, 62, 12), each = n_meas) -
                      if_else(!is.na(on_metfin) & date > on_metfin + 60, 10, 0) + rnorm(n(), 0, 4)),
      bmi = round(rep(rnorm(n, 31, 6), each = n_meas) + rnorm(n(), 0, 0.8), 1),
      chol = round(rep(rnorm(n, 4.8, 1), each = n_meas) + rnorm(n(), 0, 0.3), 1),
      hdl_chol = round(pmax(rep(rnorm(n, 1.2, 0.3), each = n_meas) + rnorm(n(), 0, 0.1), 0.3), 2),
      # implausible values (removed in the processing)
      hba1c = if_else(runif(n()) < 0.01, 200, hba1c),
      bmi = if_else(runif(n()) < 0.01, 5, bmi)
    ) %>%
    filter(runif(n()) < 0.92) %>% # some measurements (incl. some diagnostic HbA1c) are missing
    mutate(diag = diag[match(patient_id, d$patient_id)])
  # varying number of measurements per person: keep only the first 1 to 10
  n_keep <- setNames(sample(1:n_meas, n, replace = TRUE), d$patient_id)
  meas <- meas %>%
    group_by(patient_id) %>%
    filter(row_number() <= n_keep[as.character(patient_id[1])]) %>%
    ungroup()
  # ca. 5% with frequent measurements (every 10-25 days after the diagnosis, 30 of them), so that some exceed the chain length of 20 (truncation check)
  many_ids <- d$patient_id[runif(n) < 0.05]
  many <- tibble(patient_id = rep(many_ids, each = 30L), diag = rep(diag[match(many_ids, d$patient_id)], each = 30L)) %>%
    group_by(patient_id) %>%
    mutate(date = diag + cumsum(sample(10:25, n(), replace = TRUE))) %>%
    ungroup() %>%
    mutate(hba1c = round(rnorm(n(), 60, 8)), bmi = round(rnorm(n(), 31, 5), 1),
           chol = round(rnorm(n(), 4.8, 0.8), 1), hdl_chol = round(pmax(rnorm(n(), 1.2, 0.3), 0.3), 2))
  # a few measurements within the 30 days before a metformin start (for the covariate rule in intervals with a treatment change)
  pre_treat <- tibble(patient_id = d$patient_id, diag = diag, metfin = d$exp_date_metfin_first) %>%
    filter(!is.na(metfin), metfin > diag + 5, runif(n()) < 0.5) %>%
    mutate(date = metfin - sample(0:5, n(), replace = TRUE), hba1c = round(rnorm(n(), 70, 8)),
           bmi = NA_real_, chol = NA_real_, hdl_chol = NA_real_)
  # ~10% with an old HbA1c only (400-700 days before the diagnosis, i.e. still within the 2-year eligibility lookback) and no further measurement until
  # 200-400 days after the diagnosis -> trial starts with the last HbA1c more than 365 days ago (realistic, and needed so that this recency level occurs at baseline)
  old_ids <- d$patient_id[runif(n) < 0.10]
  old_hba1c <- tibble(patient_id = old_ids, diag = diag[match(old_ids, d$patient_id)]) %>%
    mutate(date = diag - sample(400:700, n(), replace = TRUE), hba1c = round(rnorm(n(), 60, 8)),
           bmi = NA_real_, chol = NA_real_, hdl_chol = NA_real_)
  late_start <- setNames(sample(200:400, length(old_ids), replace = TRUE), old_ids)
  meas <- meas %>%
    filter(!(patient_id %in% old_ids & date < diag + late_start[as.character(patient_id)]))
  meas <- bind_rows(meas, pre_treat, old_hba1c, many)
  n_chain <- 20L
  for (lab in c("hba1c", "bmi", "chol", "hdl_chol")) {
    m_lab <- meas %>% filter(!is.na(.data[[lab]])) %>% select(patient_id, diag, date, value = all_of(lab))
    m0 <- m_lab %>%
      filter(date <= diag, date >= diag - lookback_lab) %>%
      group_by(patient_id) %>% slice_max(date, n = 1, with_ties = FALSE) %>% ungroup()
    after <- m_lab %>%
      filter(date > diag, date <= studyend_date) %>%
      distinct(patient_id, date, .keep_all = TRUE) %>%
      arrange(patient_id, date) %>%
      group_by(patient_id) %>% mutate(n_m = row_number(), count = n()) %>% ungroup()
    d[[paste0("cov_num_", lab, "_m0")]] <- m0$value[match(d$patient_id, m0$patient_id)]
    d[[paste0("cov_date_", lab, "_m0")]] <- m0$date[match(d$patient_id, m0$patient_id)]
    for (n_m in 1:n_chain) {
      a <- after[after$n_m == n_m, ]
      d[[paste0("cov_num_", lab, "_m", n_m)]] <- a$value[match(d$patient_id, a$patient_id)]
      d[[paste0("cov_date_", lab, "_m", n_m)]] <- a$date[match(d$patient_id, a$patient_id)]
    }
    cnt <- distinct(after, patient_id, count)
    d[[paste0("cov_num_", lab, "_count")]] <- coalesce(as.numeric(cnt$count[match(d$patient_id, cnt$patient_id)]), 0)
  }

  d
}
