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

# Population level DUS
info(logger, "GENERATE POPULATION LEVEL DUS COHORTS")
cdm$dus_pop_level <- generateDrugUtilisationCohort(
  cdm = cdm,
  ingredientConceptId = NULL,
  conceptSetPath = conceptPath,
  studyStartDate = NULL,
  studyEndDate = NULL,
  summariseMode = "AllEras",
  daysPriorHistory = NULL,
  gapEra = 7,
  imputeDuration = "eliminate",
  durationRange = c(1, NA)
)
populationLevelAttrition <- attr(cdm$dus_pop_level, "attrition")
conceptSets <- attr(cdm$dus_pop_level, "cohortSet")

info(logger, "GENERATE DENOMINATOR COHORTS")
cdm$denominator <- generateDenominatorCohortSet(
  cdm = cdm,
  startDate = as.Date("2012-01-01"),
  endDate = as.Date("2022-12-31"),
  ageGroup = list(c(0, 150)),
  sex = c("Both"),
  daysPriorHistory = 365
)

info(logger, "ESTIMATE INCIDENCE")
inc <- estimateIncidence(
  cdm = cdm,
  denominatorTable = "denominator",
  outcomeTable = "dus_pop_level",
  outcomeCohortId = conceptSets$cohortId,
  outcomeCohortName = conceptSets$cohortName,
  interval = c("years","overall"),
  repeatedEvents = TRUE,
  outcomeWashout = 30,
  completeDatabaseIntervals = TRUE,
  minCellCount = minimum_counts,
  verbose = TRUE
)

info(logger, "ESTIMATE PERIOD PREVALENCE")
prev_period <- estimatePeriodPrevalence(
  cdm = cdm,
  denominatorTable = "denominator",
  outcomeTable = "dus_pop_level",
  outcomeCohortId = conceptSets$cohortId, 
  outcomeCohortName = conceptSets$cohortName,
  interval = "years",
  completeDatabaseIntervals = TRUE,
  fullContribution = FALSE,
  minCellCount = 5
)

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
  group_by(cohort_definition_id) %>%
  summarise(
    observations_count = as.numeric(n()),
    subjects_count = as.numeric(n_distinct(subject_id)),
    .groups = "drop"
  ) %>%
  collect() %>%
  left_join(
    cdm$dus_pat_level %>%
      mutate(duration = !!datediff("cohort_start_date", "cohort_end_date") + 1) %>%
      group_by(cohort_definition_id) %>%
      summarise(
        duration_min = min(duration, na.rm = TRUE),
        duration_max = max(duration, na.rm = TRUE),
        duration_q25 = quantile(duration, 0.25, na.rm = TRUE),
        duration_q75 = quantile(duration, 0.75, na.rm = TRUE),
        duration_median = median(duration, na.rm = TRUE),
        duration_mean = mean(duration, na.rm = TRUE),
        duration_std = sd(duration, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      collect(),
    by = "cohort_definition_id"
  ) %>%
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

info(logger, "GET TOP10 LARGE SCALE CHARACTERIZATION")
lsc <- largeScaleCharacterization(
  cdm = cdm,
  targetCohortName = "dus_pat_level",
  temporalWindows = list(c(-30, -1), c(0, 0)),
  tablesToCharacterize = "condition_occurrence",
  overlap = FALSE
)
top10covariates <- lsc$characterization %>%
  filter(concept_id > 0) %>%
  group_by(cohort_definition_id, window_id, table_id) %>%
  arrange(desc(counts)) %>%
  slice(1:10) %>%
  ungroup() %>%
  left_join(
    cdm$concept %>% select("concept_id", "concept_name") %>% collect(),
    by = "concept_id"
  )

## Write DUS results and zip them
info(logger, "GATHERING RESULTS")
study_results <- gatherIncidencePrevalenceResults(
  cdm = cdm,
  resultList = list(inc, prev_period),
  databaseName = db_name
)
study_results <- c(
  study_results,
  list(
    concept_sets = conceptSets %>% mutate(db_name = db_name),
    duration_summary = durationSummary %>% mutate(db_name = db_name),
    indication_summary = indicationSummary %>% mutate(db_name = db_name),
    population_level_attrition = populationLevelAttrition %>% mutate(db_name = db_name),
    patient_level_attrition = patientLevelAttrition %>% mutate(db_name = db_name),
    top10_covariates = top10covariates %>% mutate(db_name = db_name),
    large_scale_denominator = lsc$denominator %>% mutate(db_name = db_name),
    large_scale_tempporal_windows = lsc$temporalWindows %>% mutate(db_name = db_name)
  )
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
  zipfile = file.path(paste0(output_folder, "/C1_003_AntibioticsDUS_", db_name, "_v1.zip")),
  files = list.files(output_folder, full.names = TRUE)
)
