#######################################################################################
# DIABETES ALGORITHM COMPARISON - input dataset for the EASTWOOD algorithm
# Based on the example in diabetes-algo v0.0.16 (analysis/dataset_definition_Eastwood.py), using this project's codelists (same as in diabetes-algo repo)
# Sections 1 and 2 (observation window and population) are IDENTICAL with dataset_definition_DDSC.py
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

from ehrql import create_dataset, case, when, minimum_of
from ehrql.tables.tpp import clinical_events, patients, ons_deaths, ethnicity_from_sus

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
# 3. INPUT VARIABLES FOR THE EASTWOOD ALGORITHM (21)
#######################################################################################

## Birth date ---------------------------------------------------------------------------
dataset.birth_date = patients.date_of_birth

## Ethnicity (6 categories) -------
ethnicity_primary_care = (
    clinical_events.where(clinical_events.snomedct_code.is_in(ethnicity_codes))
    .sort_by(clinical_events.date)
    .last_for_patient()
    .snomedct_code.to_category(ethnicity_codes, default="Missing")
)
ethnicity_hospital = ethnicity_from_sus.code
no_primary_care_code = ethnicity_primary_care == "Missing"

dataset.ethnicity_cat = case(
    when((ethnicity_primary_care == "1") | (no_primary_care_code & ethnicity_hospital.is_in(["A", "B", "C"]))).then("White"),
    when((ethnicity_primary_care == "2") | (no_primary_care_code & ethnicity_hospital.is_in(["D", "E", "F", "G"]))).then("Mixed"),
    when((ethnicity_primary_care == "3") | (no_primary_care_code & ethnicity_hospital.is_in(["H", "J", "K", "L"]))).then("Asian"),
    when((ethnicity_primary_care == "4") | (no_primary_care_code & ethnicity_hospital.is_in(["M", "N", "P"]))).then("Black"),
    when((ethnicity_primary_care == "5") | (no_primary_care_code & ethnicity_hospital.is_in(["R", "S"]))).then("Other"),
    otherwise="Unknown",
)

## Type 1 diabetes ----------------------------------------------------------------------
# first code in primary care only
dataset.tmp_t1dm_primarycare_date = first_matching_event_clinical_snomed_before(
    dmalgo_type1_snomed, last_observable_date).date
# first code in primary or secondary care
dataset.t1dm_date = minimum_of(
    dataset.tmp_t1dm_primarycare_date,
    first_matching_event_apc_before(dmalgo_type1_icd10, last_observable_date).admission_date,
)
# number of codes in primary and secondary care
dataset.tmp_t1dm_count_num = (
    count_matching_event_clinical_snomed_before(dmalgo_type1_snomed, last_observable_date)
    + count_matching_event_apc_before(dmalgo_type1_icd10, last_observable_date)
)

## Type 2 diabetes ----------------------------------------------------------------------
# first code in primary care only
dataset.tmp_t2dm_primarycare_date = first_matching_event_clinical_snomed_before(
    dmalgo_type2_snomed, last_observable_date).date
# first code in primary or secondary care
dataset.t2dm_date = minimum_of(
    dataset.tmp_t2dm_primarycare_date,
    first_matching_event_apc_before(dmalgo_type2_icd10, last_observable_date).admission_date,
)
# number of codes in primary and secondary care
dataset.tmp_t2dm_count_num = (
    count_matching_event_clinical_snomed_before(dmalgo_type2_snomed, last_observable_date)
    + count_matching_event_apc_before(dmalgo_type2_icd10, last_observable_date)
)

## Other diabetes -----------------------------------------------------------------------
# Eastwood combines "other specified aetiology" and "not otherwise specified" (NOS)
# first code in primary or secondary care
dataset.otherdm_date = minimum_of(
    first_matching_event_clinical_snomed_before(dmalgo_other_snomed + dmalgo_nos_snomed, last_observable_date).date,
    first_matching_event_apc_before(dmalgo_nos_icd10, last_observable_date).admission_date,
)
# number of codes in primary and secondary care
dataset.tmp_otherdm_count_num = (
    count_matching_event_clinical_snomed_before(dmalgo_other_snomed + dmalgo_nos_snomed, last_observable_date)
    + count_matching_event_apc_before(dmalgo_nos_icd10, last_observable_date)
)

## Gestational diabetes -----------------------------------------------------------------
# first code in primary or secondary care
dataset.gestationaldm_date = minimum_of(
    first_matching_event_clinical_snomed_before(dmalgo_gestational_snomed, last_observable_date).date,
    first_matching_event_apc_before(dmalgo_gestational_icd10, last_observable_date).admission_date,
)

## Non-diagnostic diabetes codes (CTV3, primary care) -----------------------------------
dataset.tmp_poccdm_date = first_matching_event_clinical_ctv3_before(
    diabetes_diagnostic_ctv3_clinical, last_observable_date).date
dataset.tmp_poccdm_primarycare_count_num = count_matching_event_clinical_ctv3_before(
    diabetes_diagnostic_ctv3_clinical, last_observable_date)

## HbA1c (primary care) -----------------------------------------------------------------
hba1c_records = (
    clinical_events.where(clinical_events.snomedct_code.is_in(hba1c_snomed))
    .where(clinical_events.date.is_on_or_before(last_observable_date))
)
# highest value, in mmol/mol
dataset.tmp_max_hba1c_mmol_mol_num = hba1c_records.numeric_value.maximum_for_patient()
# first date on which the highest value was recorded
dataset.tmp_max_hba1c_date = (
    hba1c_records.where(hba1c_records.numeric_value == dataset.tmp_max_hba1c_mmol_mol_num)
    .sort_by(hba1c_records.date)
    .first_for_patient()
    .date
)

## Antidiabetic drugs (primary care) ----------------------------------------------------
# first insulin
dataset.tmp_insulin_dmd_date = first_matching_med_dmd_before(insulin_dmd, last_observable_date).date
# first antidiabetic drug other than insulin
dataset.tmp_antidiabetic_drugs_dmd_date = first_matching_med_dmd_before(antidiabetic_drugs_dmd, last_observable_date).date
# first antidiabetic drug other than insulin and metformin
dataset.tmp_nonmetform_drugs_dmd_date = first_matching_med_dmd_before(dmalgo_non_metformin_dmd, last_observable_date).date
# first of insulin or other antidiabetic drug
dataset.tmp_diabetes_medication_date = minimum_of(
    dataset.tmp_insulin_dmd_date,
    dataset.tmp_antidiabetic_drugs_dmd_date,
)

## First diabetes record of any kind ----------------------------------------------------
dataset.tmp_first_diabetes_diag_date = minimum_of(
    dataset.t2dm_date,
    dataset.t1dm_date,
    dataset.otherdm_date,
    dataset.gestationaldm_date,
    dataset.tmp_poccdm_date,
    dataset.tmp_diabetes_medication_date,
    dataset.tmp_nonmetform_drugs_dmd_date,
)
