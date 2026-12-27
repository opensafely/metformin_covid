################################################################################
# SEQTRIALS PIPELINE ONLY (not used by the landmark pipeline)
# Helper functions to build the SEQTaRget person-interval input data, following the data assembly steps of ("Data assembly for causal inference from healthcare databases"): 
# Within each row, covariates precede treatment precede outcome
################################################################################

# TRUE if a date falls within [start, end] (NA date = FALSE)
fn_in_period <- function(date, start, end) {
  !is.na(date) & date >= start & date <= end
}

# Index of the 30-day interval that contains a date (interval i = [diag + 30*i, diag + 30*i + 29]);
# NA if the date is NA
fn_interval_index <- function(date, diag, interval_length = 30L) {
  as.integer(floor(as.integer(date - diag) / interval_length))
}

# Latest measurement on or before a reference date, and on or after an earliest date
# patient_id, ref_date: one element per person-interval (the reference date is the interval start, or the time of the treatment change in that interval)
# earliest_date: one element per person-interval; measurements before it are ignored (ref_date - 2 years = strict 2-year lookback. diagnosis - 2 years = 2-year lookback at the diagnosis, then carried forward without a time limit)
# meas: data frame with patient_id, date, value (cleaned, one lab)
# Returns a data frame (value, date) in the order of patient_id/ref_date.
# Implemented as a data.table rolling join (last measurement with date <= ref_date).
fn_last_measurement <- function(patient_id, ref_date, meas, earliest_date) {
  q <- data.table::data.table(patient_id = patient_id, join_date = ref_date)
  m <- data.table::data.table(patient_id = meas$patient_id, join_date = meas$date,
                              m_date = meas$date, value = meas$value)
  m <- unique(m, by = c("patient_id", "join_date"), fromLast = TRUE) # one per day
  data.table::setkeyv(m, c("patient_id", "join_date"))
  res <- m[q, on = c("patient_id", "join_date"), roll = TRUE, mult = "last"]
  ok <- !is.na(res$m_date) & res$m_date >= earliest_date
  data.frame(value = data.table::fifelse(ok, res$value, NA_real_),
             date = data.table::fifelse(ok, res$m_date, as.Date(NA)))
}

# Add the shifted event columns for ONE outcome and cut the rows at the last interval
# - Row k gets the events that occur in the NEXT interval (k + 1)
# - Ordering of events: by their exact dates (also within the same interval: the event that happened first is recorded, e.g. a COVID-19 hospitalisation on day 3 and a deregistration on day 20 of the same interval => outcome is recorded/shifted). 
# -- Ties on the SAME DAY: LTFU wins over the competing event, and the competing event wins over the outcome ("LTFU > competing event > outcome", e.g. deregistration and severe COVID-19 on the same day => censored).
#   Recorded:
#     LTFU first:            cense = 1, outcome and compevent missing (coded 0, SEQTaRget does not allow NA)
#     competing event first: compevent = 1, outcome missing (coded 0), cense = 0; an outcome
#                            after the competing event is ignored
#     outcome first:         outcome = 1, cense = 0, compevent = 0
# - Last row: the row before the interval with the LTFU, the competing event or the outcome. Otherwise the row before the last fully observed interval (int_lastfull), so the outcome window of every row is complete, events in the partly observed interval containing the study end are not used.
# - PS: Rows end ALSO at the competing event since SEQTaRget fits the outcome and competing event models on the same rows and combines them into the cumulative incidence, which requires no rows after the competing event, for a TOTAL EFFECT
# - person: one row per person with patient_id, int_lastfull, the event dates date_ltfu, date_outcome, date_compevent and their interval indices int_ltfu, int_outcome, int_compevent (NA = no event)
# - rows: person-interval data with patient_id and time
fn_add_shifted_events <- function(rows, person) {
  person <- person %>%
    mutate(
      # LTFU: on or before the outcome and the competing event (wins same-day ties with both). With death as the competing event, LTFU is before it by definition, but now the comparison keeps the function correct for a non-death competing event (see row_cense)
      row_cense = if_else(!is.na(date_ltfu) &
                            (is.na(date_outcome) | date_ltfu <= date_outcome) &
                            (is.na(date_compevent) | date_ltfu <= date_compevent),
                          int_ltfu - 1L, NA_integer_),
      # competing event: before the LTFU, and on or before the outcome (wins same-day ties)
      row_compevent = if_else(!is.na(date_compevent) & (is.na(date_ltfu) | date_compevent < date_ltfu) &
                                (is.na(date_outcome) | date_compevent <= date_outcome),
                              int_compevent - 1L, NA_integer_),
      # outcome: strictly before the LTFU and the competing event
      row_outcome = if_else(!is.na(date_outcome) & (is.na(date_ltfu) | date_outcome < date_ltfu) &
                              (is.na(date_compevent) | date_outcome < date_compevent),
                            int_outcome - 1L, NA_integer_),
      last_row = pmin(row_cense, row_compevent, row_outcome, int_lastfull - 1L, na.rm = TRUE)
    )
  rows %>%
    inner_join(select(person, patient_id, row_cense, row_compevent, row_outcome, last_row), by = "patient_id") %>%
    filter(time <= last_row) %>%
    mutate(
      outcome = as.integer(coalesce(time == row_outcome, FALSE)),
      compevent = as.integer(coalesce(time == row_compevent, FALSE)),
      cense = as.integer(coalesce(time == row_cense, FALSE))
    ) %>%
    select(-row_cense, -row_compevent, -row_outcome, -last_row)
}

# Check the person-interval data against the SEQTaRget input requirements (stops on failure):
# - one row per id and time, time = 0, 1, 2, ... without gaps (SEQTaRget silently renumbers non-consecutive times, which would shift our 30-day grid)
# - binary 0/1 columns without NA (eligible, treat, outcome, compevent, cense)
# - no NA in the covariates (SEQTaRget stops on NA in any column used in a model)
# - eligible only in the trial intervals (time <= max_trial_time)
# - outcome, compevent and cense only on the last row of a person, at most one event per row
# - no empty factor level in the rows used by the models (weight_eligible == 1)
fn_check_seqtarget_input <- function(data, id, time, binary_cols, covariate_cols, max_trial_time) {
  dup <- data %>% count(.data[[id]], .data[[time]]) %>% filter(n > 1)
  if (nrow(dup) > 0) stop("Duplicate ", id, "/", time, " rows: ", nrow(dup))
  gaps <- data %>%
    group_by(.data[[id]]) %>%
    summarise(ok = min(.data[[time]]) == 0 && max(.data[[time]]) == n() - 1, .groups = "drop")
  if (!all(gaps$ok)) stop(sum(!gaps$ok), " people with a time not starting at 0 or with gaps")
  for (v in binary_cols) {
    x <- data[[v]]
    if (anyNA(x) || !all(x %in% c(0L, 1L))) stop("Column ", v, " must be 0/1 without NA")
  }
  for (v in covariate_cols) {
    if (anyNA(data[[v]])) stop("Covariate ", v, " has ", sum(is.na(data[[v]])), " NA values")
  }
  if (any(data$eligible == 1L & data[[time]] > max_trial_time)) stop("eligible = 1 after the last trial interval")
  last <- data %>% group_by(.data[[id]]) %>% mutate(is_last = .data[[time]] == max(.data[[time]])) %>% pull(is_last)
  if (any((data$outcome == 1L | data$compevent == 1L | data$cense == 1L) & !last)) stop("outcome/compevent/cense = 1 on a row that is not the last row")
  if (any(data$outcome + data$compevent + data$cense > 1L)) stop("More than one event on one row")
  # Every level of a categorical covariate must occur in the rows the models use (from the first eligible trial on, weight_eligible == 1);
  # An empty level gives an all-zero column and SEQTaRget's models fail (NaN coefficients)
  # The same at the trial starts (eligible == 1): SEQTaRget builds the baseline copies (_bas) from these rows, with the full level list
  for (rows_label in c("from the first eligible trial on", "at the trial starts (_bas)")) {
    model_rows <- if (rows_label == "at the trial starts (_bas)") data[data$eligible == 1L, ] else data[data$weight_eligible == 1L, ]
    for (v in covariate_cols) {
      if (is.factor(data[[v]]) || is.character(data[[v]])) {
        all_levels <- if (is.factor(data[[v]])) levels(data[[v]]) else unique(data[[v]])
        empty <- setdiff(all_levels, unique(as.character(model_rows[[v]])))
        if (length(empty) > 0) stop("Covariate ", v, ": level(s) without any row ", rows_label, ": ", paste(empty, collapse = ", "))
      }
    }
  }
  invisible(TRUE)
}

# Control trials with a deviation: control trial starts (eligible = 1, treat = 0) of people who start a drug (treat = 1) in a later row. In PP they are censored at the drug start, in ITT they stay control trials
# Returns the deviating control trial-start rows (one row per trial)
fn_deviating_control_trials <- function(data) {
  first_treat <- data %>% filter(treat == 1L) %>% summarise(t_treat = min(time), .by = patient_id)
  data %>%
    filter(eligible == 1L, treat == 0L) %>%
    inner_join(first_treat, by = "patient_id") %>%
    filter(t_treat > time)
}
