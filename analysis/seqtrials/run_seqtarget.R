################################################################################
# SEQTRIALS PIPELINE - run SEQTaRget::SEQuential() - for one outcome and one analysis, and save the results
# All settings come from prepare_seqtarget.R (spec.rds): nothing to change here when adding outcomes or analyses
#
# Usage: see yaml file: r:v2 analysis/seqtrials/run_seqtarget.R <outcome> <analysis> [test]
#   <outcome>  = e.g. severecovid (as defined in prepare_seqtarget.R)
#   <analysis> = itt, pp or pp_p99 (as defined in prepare_seqtarget.R)
#   test       = optional, runs without the bootstrap !! (just to test, locally)
#
# Input (from prepare_seqtarget.R): output/seqtrials/seqtarget/
#   - input_<outcome>.arrow: the data
#   - spec.rds:              the outcomes, and the SEQuential() arguments and SEQopts() options of each analysis
#
# Output: output/seqtrials/seqtarget/results/<outcome>/<analysis>/ (all moderately_sensitive)
#   - risks.csv: risk (cumulative incidence) per arm at the risk times, with bootstrap CIs
#   - contrasts.csv: risk difference and risk ratio, treated vs control, with bootstrap CIs
#   - curves.csv: cumulative incidence per arm over the whole follow-up
#   - counts_midpoint6.csv: people, trial starts, events and deviations per arm (midpoint 6)
#   - weights.csv: distribution of the weights (percentiles, no minimum/maximum)
#   - coefficients.csv: coefficients and SEs of every model of the analysis (outcome, competing event, treatment and LTFU weights)
#
# Notes:
# - We can't use print(fit): SEQTaRget's print method crashes for the PP analysis ("subscript out of bounds"). Reason:
#   SEQTaRget fits a treatment weight model per arm, but in our case the treated never stop, so there is nothing to model, and is dropped from the list of models, which then has only 1 element
# - So, we read the results from the slots of the result object directly. SEQTaRget stores them per subgroup (we have none, so: [[1]]), the models and weight statistics additionally via fit ([[1]] = full data)
################################################################################

################################################################################
# 0.0 Import libraries and functions
################################################################################
library('SEQTaRget')
library('arrow')
library('readr')
library('here')
library('dplyr')
source(here::here("analysis", "functions", "utility.R")) # fn_roundmid_any()
source(here::here("analysis", "seqtrials", "functions", "fn_seqtarget_helpers.R")) # fn_deviating_control_trials()

################################################################################
# 0.1 Settings: outcome and analysis from the command line
################################################################################
args <- commandArgs(trailingOnly = TRUE)
OUTCOME <- if (length(args) >= 1) args[[1]] else "severecovid"
ANALYSIS <- if (length(args) >= 2) args[[2]] else "itt"
TEST_RUN <- "test" %in% args # e.g. "run_seqtarget.R severecovid pp test": no bootstrap, just for testing
threshold <- 6 # midpoint rounding for released counts

in_dir <- here::here("output", "seqtrials", "seqtarget")
out_dir <- here::here("output", "seqtrials", "seqtarget", "results", OUTCOME, ANALYSIS)
fs::dir_create(out_dir)
fn_save <- function(df, what) write_csv(mutate(df, outcome = OUTCOME, analysis = analysis$label, .before = 1),
                                        file.path(out_dir, paste0(what, ".csv")))

################################################################################
# 1.0 Import the specification and the data, see prepare_seqtarget.R
################################################################################
spec <- readRDS(file.path(in_dir, "spec.rds"))
# check that correct command line arguments were used
if (!OUTCOME %in% spec$outcomes$outcome) stop("Unknown outcome '", OUTCOME, "'. Use one of: ", paste(spec$outcomes$outcome, collapse = ", "))
if (!ANALYSIS %in% names(spec$analyses)) stop("Unknown analysis '", ANALYSIS, "'. Use one of: ", paste(names(spec$analyses), collapse = ", "))
labels <- spec$outcomes[spec$outcomes$outcome == OUTCOME, ] # outcome_label, compevent_label
analysis <- spec$analyses[[ANALYSIS]] # the SEQuential() arguments and SEQopts() options of this analysis
if (TEST_RUN) analysis$options$bootstrap <- FALSE
print(paste("Outcome:", labels$outcome_label, "| Analysis:", analysis$label))

data <- as.data.frame(read_feather(file.path(in_dir, paste0("input_", OUTCOME, ".arrow"))))

################################################################################
# 2.0 Run SEQuential()
################################################################################
# do.call() spells out the full call: SEQuential(data, id.col = ..., time.col = ..., ..., method = ..., options = SEQopts(...))
fit <- do.call(SEQuential, c(
  list(data = data),
  analysis$args,
  list(options = do.call(SEQopts, analysis$options))
))
print(paste("Run time:", fit@time)) # to see how long the fit and bootstrap took

################################################################################
# 3.0 Extract and save the results
################################################################################
arm_label <- function(a) if_else(as.character(a) == "1", "Treated (metformin)", "Control (no antidiabetic drug)")
col_or_na <- function(df, col) if (col %in% names(df)) df[[col]] else NA_real_ # CI columns exist with the bootstrap only

#### 3.1 Risk per arm at the risk times (SEQTaRget snaps each time to the latest available follow-up)
risks <- as.data.frame(fit@risk.data[[1]])
fn_save(tibble(followup = risks$Followup, arm = arm_label(risks$A), risk = risks$Risk,
               risk_lci = col_or_na(risks, "95% LCI"), risk_uci = col_or_na(risks, "95% UCI")) %>%
          arrange(followup, arm),
        "risks")

#### 3.2 Treated vs control: risk difference (treated - control) and risk ratio (treated / control)
# SEQTaRget lists both directions: A_x = inc_0 and A_y = inc_1 is treated vs control
contrasts <- as.data.frame(fit@risk.comparison[[1]]) %>% filter(as.character(A_x) == "inc_0", as.character(A_y) == "inc_1")
fn_save(tibble(followup = contrasts$Followup,
               risk_difference = contrasts$`Risk Difference`,
               rd_lci = col_or_na(contrasts, "RD 95% LCI"), rd_uci = col_or_na(contrasts, "RD 95% UCI"),
               risk_ratio = contrasts$`Risk Ratio`,
               rr_lci = col_or_na(contrasts, "RR 95% LCI"), rr_uci = col_or_na(contrasts, "RR 95% UCI")) %>%
          arrange(followup),
        "contrasts")

#### 3.3 Cumulative incidence per arm over the follow-up (risk_0 / risk_1, with the competing event = cumulative incidence)
curves <- as.data.frame(fit@survival.data[[1]]) %>% filter(as.character(variable) %in% c("risk_0", "risk_1"))
fn_save(tibble(followup = curves$followup, arm = arm_label(sub("risk_", "", curves$variable)), risk = curves$value,
               risk_lci = col_or_na(curves, "LCI"), risk_uci = col_or_na(curves, "UCI")) %>%
          arrange(arm, followup),
        "curves")

#### 3.4 Counts per arm, midpoint 6 rounded
# "People" = unique people; "in trials" = counted once per trial (a control event is counted in every trial the person is in)
# Deviations from the data itself (SEQTaRget's switch tables: its "unique" table counts rows of the input data, not people)
fn_count_table <- function(tbl, what) tibble(count = what, arm = arm_label(tbl[[1]]$treat_bas), n = tbl[[1]]$n)
trial_starts <- data[data$eligible == 1L, ]
deviating <- fn_deviating_control_trials(data)
counts <- bind_rows(
  fn_count_table(fit@info$followup.unique, "People"),
  tibble(count = "Trial starts", arm = arm_label(c(0L, 1L)), n = c(sum(trial_starts$treat == 0L), sum(trial_starts$treat == 1L))),
  fn_count_table(fit@info$followup.nonunique, "Person-intervals in the trials (expanded data)"),
  fn_count_table(fit@info$outcome.unique, paste0("People with the outcome (", labels$outcome_label, ")")),
  fn_count_table(fit@info$outcome.nonunique, "Outcomes in trials"),
  fn_count_table(fit@info$compevent.unique, paste0("People with the competing event (", labels$compevent_label, ")")),
  fn_count_table(fit@info$compevent.nonunique, "Competing events in trials"),
  tibble(count = c("People with a deviating control trial (drug start; censored in PP)",
                   "Control trials with a deviation (drug start; censored in PP)"),
         arm = arm_label(0L), n = c(n_distinct(deviating$patient_id), nrow(deviating)))
)
fn_save(counts %>% mutate(n_midpoint6 = fn_roundmid_any(n, threshold)) %>% select(-n), "counts_midpoint6")

#### 3.5 Weights: percentiles of the weights used in the outcome model (minimum and maximum not released)
# SEQTaRget computes these BEFORE truncation: in pp_p99 they are the same as in pp, but the weights in the outcome model are then cut at p01 and p99 of this table
weight_stats <- fit@weight.statistics[[1]][[1]]
weight_cols <- c("sd", "p01", "p25", "p50", "p75", "p99")
fn_save(tibble(statistic = weight_cols, value = unlist(weight_stats[weight_cols])), "weights")

#### 3.6 Coefficients of all models (fits on the full data)
# - The SEs are model-based (for the weighted outcome model they ignore the weights, so, use the bootstrap CIs of the risks for inference, not these SEs)
# - Outcome and competing event models: pooled logistic regression of the event in the next interval
# - Treatment weights (PP): probability of starting a drug in the control arm. Only one model per numerator/denominator: SEQTaRget skips the treated arm's model (nothing to model) and drops it from the list
# - LTFU weights: probability of staying registered (SEQTaRget models 1 - cense)
if (length(weight_stats$coef.denominator) > 1) stop("Treatment weight models for both arms: label them by arm in 3.6")
coef_models <- list(
  "Outcome" = fit@outcome.model[[1]][[1]],
  "Competing event" = fit@ce.model[[1]][[1]],
  "Treatment weights, numerator (control arm)" = weight_stats$coef.numerator[1][[1]],     # NULL in ITT
  "Treatment weights, denominator (control arm)" = weight_stats$coef.denominator[1][[1]], # NULL in ITT
  "LTFU weights, numerator" = weight_stats$ncense.coef,
  "LTFU weights, denominator" = weight_stats$dcense.coef
)
coef_models <- Filter(Negate(is.null), coef_models)
coefficients <- bind_rows(Map(function(m, model) {
  tibble(model = model, term = names(m$coefficients), estimate = unname(m$coefficients), se = m$se, converged = m$converged)
}, coef_models, names(coef_models)))
fn_save(coefficients, "coefficients")

print(paste("SEQTaRget results saved:", OUTCOME, ANALYSIS))
