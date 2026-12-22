#######################################################################################
# DIABETES ALGORITHM COMPARISON - input dataset for the DDSC algorithm
# Based on the example in diabetes-algo v0.0.16 (analysis/dataset_definition_DDSC.py), using this project's codelists (same as in diabetes-algo repo)
# Sections 1 and 2 (observation window and population) are IDENTICAL with dataset_definition_Eastwood.py
#######################################################################################


#######################################################################################
# IMPORT
#######################################################################################
# point ehrQL to the subfolder
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
from datetime import date

from ehrql import create_dataset, case, when, minimum_of, days
from ehrql.tables.tpp import clinical_events, patients, ons_deaths

from codelists import *
from variable_helper_functions import *


#######################################################################################
# 1. OBSERVATION WINDOW
# All records up to the last observable date: the study end date of this repo, or the date of death if this is earlier
#######################################################################################
with open("output/seqtrials/study_dates.json") as f:
    study_dates = json.load(f)
studyend_date = date.fromisoformat(study_dates["studyend_date"])

last_observable_date = case(
    when(ons_deaths.date.is_on_or_before(studyend_date)).then(ons_deaths.date),
    otherwise=studyend_date,
)


#######################################################################################
# 2. POPULATION
# Anyone with at least one diabetes-related record used by either algorithm
# People without any such record are "DM_unlikely" in both algorithms by definition, so leaving them out changes nothing in the comparison but keeps the extract small
#######################################################################################
has_diabetes_code_primary_care = (
    clinical_events.where(clinical_events.snomedct_code.is_in(
        dmalgo_type1_snomed + dmalgo_type2_snomed + dmalgo_other_snomed
        + dmalgo_nos_snomed + dmalgo_gestational_snomed
    ))
    .where(clinical_events.date.is_on_or_before(last_observable_date))
    .exists_for_patient()
)

has_diabetes_code_hospital = first_matching_event_apc_before(
    dmalgo_type1_icd10 + dmalgo_type2_icd10 + dmalgo_nos_icd10 + dmalgo_gestational_icd10,
    last_observable_date
).exists_for_patient()

has_nondiagnostic_diabetes_code = first_matching_event_clinical_ctv3_before(
    diabetes_diagnostic_ctv3_clinical, last_observable_date
).exists_for_patient()

has_antidiabetic_drug = first_matching_med_dmd_before(
    insulin_dmd + antidiabetic_drugs_dmd + dmalgo_non_metformin_dmd, last_observable_date
).exists_for_patient()

has_high_hba1c = (
    clinical_events.where(clinical_events.snomedct_code.is_in(hba1c_snomed))
    .where(clinical_events.numeric_value >= 47.5)
    .where(clinical_events.date.is_on_or_before(last_observable_date))
    .exists_for_patient()
)

dataset = create_dataset()
dataset.configure_dummy_data(population_size=5000)
dataset.define_population(
    has_diabetes_code_primary_care
    | has_diabetes_code_hospital
    | has_nondiagnostic_diabetes_code
    | has_antidiabetic_drug
    | has_high_hba1c
)


#######################################################################################
# 3. INPUT VARIABLES FOR THE DDSC ALGORITHM (14)
#######################################################################################

## Last observable date and birth date --------------------------------------------------
dataset.last_observable_date = last_observable_date
dataset.birth_date = patients.date_of_birth

## Type 1 diabetes ----------------------------------------------------------------------
# first code in primary or secondary care
dataset.t1dm_date = minimum_of(
    first_matching_event_clinical_snomed_before(dmalgo_type1_snomed, last_observable_date).date,
    first_matching_event_apc_before(dmalgo_type1_icd10, last_observable_date).admission_date,
)
# number of codes in primary and secondary care
dataset.t1dm_count_num = (
    count_matching_event_clinical_snomed_before(dmalgo_type1_snomed, last_observable_date)
    + count_matching_event_apc_before(dmalgo_type1_icd10, last_observable_date)
)

## Type 2 diabetes ----------------------------------------------------------------------
# first code in primary or secondary care
dataset.t2dm_date = minimum_of(
    first_matching_event_clinical_snomed_before(dmalgo_type2_snomed, last_observable_date).date,
    first_matching_event_apc_before(dmalgo_type2_icd10, last_observable_date).admission_date,
)
# number of codes in primary and secondary care
dataset.t2dm_count_num = (
    count_matching_event_clinical_snomed_before(dmalgo_type2_snomed, last_observable_date)
    + count_matching_event_apc_before(dmalgo_type2_icd10, last_observable_date)
)

## Diabetes of other specified aetiology ------------------------------------------------
# first code in primary care only
dataset.otherdm_date = first_matching_event_clinical_snomed_before(
    dmalgo_other_snomed, last_observable_date).date

## Diabetes not otherwise specified (NOS) -----------------------------------------------
# first code in primary or secondary care
dataset.nosdm_date = minimum_of(
    first_matching_event_clinical_snomed_before(dmalgo_nos_snomed, last_observable_date).date,
    first_matching_event_apc_before(dmalgo_nos_icd10, last_observable_date).admission_date,
)

## Antidiabetic drugs (primary care) ----------------------------------------------------
# first and last insulin
dataset.insulin_date = first_matching_med_dmd_before(insulin_dmd, last_observable_date).date
dataset.last_insulin_date = last_matching_med_dmd_before(insulin_dmd, last_observable_date).date
# first antidiabetic drug other than insulin
dataset.antidiabetic_drug_date = first_matching_med_dmd_before(antidiabetic_drugs_dmd, last_observable_date).date
# first of insulin or other antidiabetic drug
dataset.diabetes_medication_date = minimum_of(
    dataset.insulin_date,
    dataset.antidiabetic_drug_date,
)

## Two consecutive high HbA1c readings (primary care) -----------------------------------
# Date of the first of two readings >= 48 mmol/mol that are at most 2 years (730 days) apart,
# looking at the first 30 high readings after birth.
# Uses get_two_consecutive_high_hba1c(), copied unchanged from diabetes-algo v0.0.16 (analysis/variable_helper_functions.py)
def get_two_consecutive_high_hba1c(dataset, start_date, end_date, codelist, threshold, gap_days, limit, column_name):
    prev_hba1c_date = start_date
    candidate_dates = []
    base_events = (
        clinical_events.where(clinical_events.snomedct_code.is_in(codelist))
        .where(clinical_events.numeric_value >= threshold)
        .where(clinical_events.date.is_after(start_date))
        .where(clinical_events.date.is_on_or_before(end_date))
        .sort_by(clinical_events.date)
    )

    for i in range(limit):
        event_date = (
            base_events
            .where(base_events.date.is_after(prev_hba1c_date))
            .first_for_patient()
            .date
        )
        if i > 0:
            diff_days = (event_date - prev_hba1c_date).days
            candidate_dates.append(
                case(
                  when(
                     event_date.is_not_null()
                     & (diff_days <= gap_days)
                 ).then(prev_hba1c_date)
              )
            )
        prev_hba1c_date = event_date
    dataset.add_column(column_name, minimum_of(*candidate_dates))

get_two_consecutive_high_hba1c(
    dataset,
    start_date=patients.date_of_birth,
    end_date=last_observable_date,
    codelist=hba1c_snomed,
    threshold=48,
    gap_days=730,
    limit=30,
    column_name="two_consecutive_high_hba1c_date"
)

## Diagnosis date -----------------------------------------------------------------------
# first diabetes code of any type
first_diabetes_code_date = minimum_of(
    dataset.t1dm_date,
    dataset.t2dm_date,
    dataset.otherdm_date,
    dataset.nosdm_date,
)
# the high HbA1c date only counts if there is no diabetes code,
# or if it is more than 1 year before the first diabetes code
high_hba1c_date_if_earlier = case(
    when(first_diabetes_code_date.is_null()).then(dataset.two_consecutive_high_hba1c_date),
    when(dataset.two_consecutive_high_hba1c_date.is_on_or_before(first_diabetes_code_date - days(365)))
        .then(dataset.two_consecutive_high_hba1c_date),
)
# diagnosis date = first diabetes code, or the high HbA1c date if this counts and is earlier
dataset.first_diabetes_diag_or_high_hba1c_date = minimum_of(
    first_diabetes_code_date,
    high_hba1c_date_if_earlier,
)
