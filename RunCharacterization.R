# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# This study code contains unmodified open source dependencies.

# create logger
log_file <- paste0(output_folder, "/log.txt")
logger <- create.logger()
logfile(logger) <- log_file
level(logger) <- "INFO"

# if SIDIAP filter cdm$drug_exposure
if (db_name == "SIDIAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    compute()
}

# generate table names
info(logger, "GENERATE TABLE NAMES")
indication_table_name <- paste0(stem_table, "_indication")

# instantiate necessary cohorts
## generate indication cohorts
info(logger, "INSTANTIATE INDICATION COHORTS")
indicationCohorts <- readCohortSet(
  path = here("InstantiateCohorts", "IndicationCohorts")
)
cdm <- generateCohortSet(
  cdm = cdm,
  cohortSet = indicationCohorts,
  cohortTableName = indication_table_name,
  overwrite = TRUE
)

conceptPath <- here("InstantiateCohorts", "PopulationDUSConceptSets")

info(logger, "GET PATIENT LEVEL COHORTS")
cdm$dus_pat_level <- generateDrugUtilisationCohort(
  cdm = cdm,
  ingredientConceptId = NULL,
  conceptSetPath = conceptPath,
  studyStartDate = as.Date("2012-01-01"),
  studyEndDate = as.Date("2022-12-31"),
  summariseMode = "AllEras",
  daysPriorHistory = 365,
  gapEra = 7,
  priorUseWashout = 30,
  imputeDuration = "eliminate",
  durationRange = c(1, NA)
)
patientLevelAttrition <- attr(cdm$dus_pat_level, "attrition")
conceptSetsPatientLevel <- attr(cdm$dus_pat_level, "cohortSet")

info(logger, "GET INDICATIONS")
indicationList <- getIndication(
  cdm = cdm,
  targetCohortName = "dus_pat_level",
  targetCohortDefinitionIds = NULL,
  indicationCohortName = indication_table_name,
  indicationDefinitionSet = indicationCohorts,
  indicationGap = c(7, 30),
  unknownIndicationTables = c("condition_occurrence", "observation")
)

info(logger, "GET DURATION INFORMATION")
durationSummary <- cdm$dus_pat_level %>%
  mutate(duration = !!datediff("cohort_start_date", "cohort_end_date") + 1) %>%
  group_by(cohort_definition_id) %>%
  summarise(
    observations_count = as.numeric(n()),
    subjects_count = as.numeric(n_distinct(subject_id)),
    duration_min = min(duration, na.rm = TRUE),
    duration_max = max(duration, na.rm = TRUE),
    duration_q25 = quantile(duration, 0.25, na.rm = TRUE),
    duration_q75 = quantile(duration, 0.5, na.rm = TRUE),
    duration_median = median(duration, na.rm = TRUE),
    duration_mean = mean(duration, na.rm = TRUE),
    duration_std = sd(duration, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  collect() %>%
  pivot_longer(
    cols = !cohort_definition_id, 
    names_to = c("variable", "estimate"), 
    names_sep = "_", 
    values_to = "value"
  )

info(logger, "SUMMARISE INDICATION TABLE")
indicationSummary <- summariseDoseIndicationTable(
  cdm = cdm,
  strataCohortName = "dus_pat_level",
  indicationList = indicationList,
  minimumCellCounts = minimum_counts
)

## Write DUS results and zip them
info(logger, "GATHERING RESULTS")
study_results <- list(
  concept_sets_patient_level = conceptSetsPatientLevel %>% mutate(db_name = db_name),
  duration_summary = durationSummary %>% mutate(db_name = db_name),
  indication_summary = indicationSummary %>% mutate(db_name = db_name),
  patient_level_attrition = patientLevelAttrition %>% mutate(db_name = db_name)
)

info(logger, "WRITING CSV FILES")
lapply(names(study_results), function(x) {
  result <- study_results[[x]]
  utils::write.csv(
    result, file = paste0(output_folder, "/", x, ".csv"), row.names = FALSE
  )
})
info(logger, "ZIPPING RESULTS")
output_folder <- basename(output_folder)
zip(
  zipfile = file.path(paste0(output_folder, "/C1_003_AntibioticsDUS_", db_name, "_v3.zip")),
  files = list.files(output_folder, full.names = TRUE)
)
