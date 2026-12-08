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

# 20230424 Fatal error


populationLevelAttrition <- attr(cdm$dus_pop_level, "attrition")
conceptSets <- attr(cdm$dus_pop_level, "cohortSet")

info(logger, "GENERATE DENOMINATOR COHORTS")
cdm$denominator <- generateDenominatorCohortSet(
  cdm = cdm,
  startDate = as.Date("2012-01-01"),
  endDate = as.Date("2022-12-31"),
  sex = c("Both"),
  ageGroup = list(c(0,150)),
  daysPriorHistory = 365
)

info(logger, "ESTIMATE INCIDENCE TEST")
inc <- estimateIncidence(
  cdm = cdm,
  denominatorTable = "denominator",
  outcomeTable = "dus_pop_level",
  outcomeCohortId = conceptSets$cohortId,
  interval = c("overall"),
  repeatedEvents = TRUE,
  outcomeWashout = 30,
  completeDatabaseIntervals = TRUE,
  minCellCount = minimum_counts,
  verbose = TRUE
)
# Error in UseMethod("cohortCount") : 
#   no applicable method for 'cohortCount' applied to an object of class "c('tbl_Microsoft SQL Server',
# 'tbl_dbi', 'tbl_sql', 'tbl_lazy', 'tbl')"
# Deze foutmelding komt meteen.


