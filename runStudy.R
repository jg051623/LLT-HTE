# site-library is reused from the previous study folder when this one
# does not carry its own copy.
for (lib in c("./site-library", "../261016/site-library")) {
  if (dir.exists(lib)) { .libPaths(lib); break }
}
library(dplyr)
library(lubridate)

source("./R/createCohort.R")
source("./R/createFeatures.R")
source("./R/createOutcome.R")
source("./R/verifyBaselineLabs.R")
source("./R/processLdlOutcome.R")
source("./R/mergeFeatures.R")
source("./R/mergeOutcome.R")

##### INPUT #####
# Credentials come from the environment, not from the script, so they
# are not committed or shared with the code.
#
#   Sys.setenv(CDM_SERVER   = "10.8.10.76")
#   Sys.setenv(CDM_USER     = "cdm_sel_user")
#   Sys.setenv(CDM_PASSWORD = "...")
#
# (or put them in ~/.Renviron)
cdmServer <- Sys.getenv("CDM_SERVER")
cdmUser <- Sys.getenv("CDM_USER")
cdmPassword <- Sys.getenv("CDM_PASSWORD")

if (any(c(cdmServer, cdmUser, cdmPassword) == "")) {
  stop(
    "Set CDM_SERVER, CDM_USER and CDM_PASSWORD before running the extraction."
  )
}

connectionDetails <- DatabaseConnector::createConnectionDetails(
  dbms = "sql server",
  server = cdmServer,
  user = cdmUser,
  password = cdmPassword,
  pathToDriver = getwd()
)




# The name of the database schema where the OMOP CDM data can be found:
cdmDatabaseSchema <- "CDM54_2601.CDM"

# The name of the database schema and table where the study-specific cohorts will be instantiated:
cohortDatabaseSchema <- "CohortDB.dbo"
cohortTable <- "C20261231_sbkim_llt_hte_260820"
oracleTempSchema = NULL

dataFolder <- "./Data"
outputFolder <- "./output"

dir.create(dataFolder, recursive = TRUE, showWarnings = FALSE)
dir.create(outputFolder, recursive = TRUE, showWarnings = FALSE)

ParallelLogger::unregisterLogger(
  "DEFAULT_FILE_LOGGER",
  silent = TRUE
)

ParallelLogger::unregisterLogger(
  "DEFAULT_ERRORREPORT_LOGGER",
  silent = TRUE
)

ParallelLogger::addDefaultFileLogger(
  file.path(outputFolder, "log.txt")
)

ParallelLogger::addDefaultErrorReportLogger(
  file.path(outputFolder, "errorReportR.txt")
)

# ============================================================
# 1. Create cohorts
# ============================================================

# createCohort(
#   connectionDetails,
#   cdmDatabaseSchema,
#   vocabularyDatabaseSchema = cdmDatabaseSchema,
#   cohortDatabaseSchema,
#   cohortTable,
#   oracleTempSchema = NULL,
#   outputFolder,
#   dataFolder
# )

# ============================================================
# 2. Extract non-lab features AND the baseline lab values
#
# 261208 selects each lab's baseline value in SQL, so this step
# returns one row per episode per lab instead of every measurement in
# the window. See inst/sql/CreateLabBaseline.sql.
#
# labWindowDays is how far before index a measurement may be and
# still count as baseline: 365, down from 730. A lipid panel two
# years before the index prescription is history rather than
# baseline, and that predicate is also what made the MEASUREMENT
# scan expensive.
# ============================================================

labWindowDays <- 365

createFeatures(
  connectionDetails,
  cdmDatabaseSchema,
  vocabularyDatabaseSchema = cdmDatabaseSchema,
  cohortDatabaseSchema,
  cohortTable = cohortTable,
  oracleTempSchema = NULL,
  dataFolder,
  labWindowDays = labWindowDays
)

# ============================================================
# 3. Extract raw LDL outcome measurements
# ============================================================

createOutcome(
  connectionDetails,
  cdmDatabaseSchema,
  vocabularyDatabaseSchema = cdmDatabaseSchema,
  cohortDatabaseSchema,
  cohortTable = cohortTable,
  oracleTempSchema = NULL,
  dataFolder
)

# ============================================================
# 4. Verify the baseline lab selection
#
# The selection itself happened in step 2, in SQL:
#
# - numeric, positive, dated, within labWindowDays before index
# - inside the plausible range from features.csv
# - dominant unit only
# - several measurements on one date -> their mean
# - the date closest to index
#
# Through 261207 these five steps ran here, in R
# (processBaselineLabs), on every measurement in a two-year window.
# That transfer was the slow step of the extraction and almost all of
# it was discarded -- the episode keeps one value per lab.
#
# What is left here is the check, not the work: one row per episode
# per lab, every value in range, one unit per lab, nothing dated
# after index or outside the window. Pushing logic into SQL puts it
# where it cannot be read at a glance, so it is held to its contract
# rather than trusted. It also writes labCleaningSummary.csv and
# labUnitSummary.csv from the counts the SQL recorded as it went.
# ============================================================

verifyBaselineLabs(
  dataFolder = dataFolder,
  settingsFile = file.path(
    "inst",
    "settings",
    "features.csv"
  ),
  outputFolder = file.path(
    dataFolder,
    "baseline_labs"
  ),
  labWindowDays = labWindowDays,
  verbose = TRUE
)

# ============================================================
# 5. Merge eligible cohort + non-lab features + baseline labs
#
# Episode key:
# cohortDefinitionId + subjectId + cohortStartDate
# ============================================================

eligibleCohort <- readRDS(
  file.path(dataFolder, "eligibleCohort.rds")
)

features <- readRDS(
  file.path(dataFolder, "features.rds")
)

mergeFeatures(
  eligibleCohort = eligibleCohort,
  features = features,
  dataFolder = dataFolder,
  settingsFile = file.path(
    "inst",
    "settings",
    "features.csv"
  ),
  baselineLabsFile = file.path(
    dataFolder,
    "baseline_labs",
    "baselineLabs.rds"
  ),
  outputFile = file.path(
    dataFolder,
    "eligible_cohort_feature_merged.rds"
  )
)

# ============================================================
# 6. Process 1-year LDL outcomes
#
# Both:
# - 3-15 months after cohortStartDate
# - same-day multiple LDL measurements -> mean
# - select measurement closest to 12 months
#
# On-treatment:
# - measurementDate <= cohortEndDate
#
# ITT:
# - cohortEndDate ignored
# ============================================================

processLdlOutcome(
  dataFolder = dataFolder,
  inputFile = file.path(
    dataFolder,
    "ldlOutcome.rds"
  ),
  settingsFile = file.path(
    "inst",
    "settings",
    "outcome.csv"
  ),
  onTreatmentFile = file.path(
    dataFolder,
    "ldlOutcome_1year_on_treatment.rds"
  ),
  ittFile = file.path(
    dataFolder,
    "ldlOutcome_1year_itt.rds"
  ),
  minMonths = 3,
  maxMonths = 15,
  targetMonths = 12,
  verbose = TRUE
)

featureCohort <- readRDS(
  file.path(
    dataFolder,
    "eligible_cohort_feature_merged.rds"
  )
)

mergeOutcome(
  featureCohort = featureCohort,
  dataFolder = dataFolder
)

