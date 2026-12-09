# ============================================================
# 02.rwd_preprocessing.R
#
# Builds the model-development data for ONE population and writes it
# into the folder of every active setting that uses that population.
#
# `currentPopulation` must be set before this file is sourced;
# run_analysis.R does that.
#
# Input : Data/analysis_cohort_<estimand>.rds      (runStudy.R)
# Output: Data/<setting>/rwd_train.rds
#         Data/<setting>/rwd_internal.rds
#         Data/<setting>/rwd_preprocess_info.rds
#         table/lab_missingness.csv       <- how much is imputed
#         table/lab_implausible.csv       <- values outside the range
#         table/outcome_availability.csv  <- every outcome, per arm
#         table/arm_balance_pairwise.csv  <- SMD, all six arm pairs
#
# Differences from 261110
#
#  - FOUR populations instead of two: prevalent-user and new-user,
#    each plain and ASCVD. A population is selected by cohort id
#    through armCohortIds(), so adding one is a change to 01.config.R
#    alone.
#
#  - THREE settings per population, one per outcome. They share this
#    dataset; only config$outcomeVar differs, so all three outcome
#    columns are written and each setting picks its own downstream.
#    lnLdlRatio and lnLdlRatioImputed differ only in whether the
#    denominator may be imputed, so the row counts in
#    rwd_population_counts.csv are the comparison between them.
#
#  - priorStatin and priorEzetimibe are BINARY (any exposure in the
#    365 days before index). The 261110 three-level intensity ordinal
#    was partly a deterministic function of the arm -- the
#    high-intensity monotherapy cohort structurally could not have a
#    prior high-intensity statin -- which left an empty cell in the
#    reference arm of every arm-by-covariate interaction.
#
#  - Implausible laboratory values become MISSING and are imputed,
#    using the ranges in features.csv. 261110 deleted training rows
#    with an iterative mean +- 3 SD rule and winsorized the rest.
#
#  - lnLdlRatio = log(1-year LDL / baseline LDL) is derived from the
#    OBSERVED baseline LDL, before imputation, so a patient with no
#    baseline LDL drops out of the lnRatio settings rather than
#    carrying an outcome built on an invented denominator.
#
#  - lnLdlRatioImputed is the same ratio over the baseline LDL AFTER
#    imputation, built in section 9b, so that patient is kept. It is
#    its own setting, not a switch: the pair is the analysis.
#
#  - Missingness is reported per variable per arm BEFORE imputation,
#    so the number of values the bagged-tree imputer invents is on
#    the record rather than in the log.
#
#  - No propensity-score matching. arm_balance_pairwise.csv reports
#    the standardised mean difference of every predictor for every
#    one of the six arm pairs.
# ============================================================

config <- analysisConfig

if (!exists("currentPopulation") || is.null(currentPopulation)) {
  stop(
    "currentPopulation is not set. Source this from run_analysis.R, ",
    "or set it to one of: ",
    paste(names(config$populations), collapse = ", ")
  )
}

populationSpec <- config$populations[[currentPopulation]]
if (is.null(populationSpec)) {
  stop("Unknown population: ", currentPopulation)
}

# The active settings built from this population -- one per outcome.
settingNamesHere <- settingsForPopulation(currentPopulation, config)

if (length(settingNamesHere) == 0) {
  message(
    "No active setting uses population '", currentPopulation, "'; skipped."
  )
} else {

cat("\n============================================================\n")
cat("Population: ", currentPopulation, " - ", populationSpec$label, "\n", sep = "")
cat("Settings built from it: ",
    paste(settingNamesHere, collapse = ", "), "\n", sep = "")
cat("New-user (LLT washout) population: ",
    isNewUserPopulation(currentPopulation, config), "\n", sep = "")
cat("============================================================\n")

estimandSuffix <- if (identical(config$estimand, "itt")) "itt" else "on_treatment"

analysisFile <- file.path(
  rootDataFolder, paste0("analysis_cohort_", estimandSuffix, ".rds")
)

if (!file.exists(analysisFile)) {
  stop(
    "RWD analysis cohort not found: ", analysisFile,
    "\nRun runStudy.R first."
  )
}

df <- readRDS(analysisFile)
rownames(df) <- NULL

message("Raw episodes in the extract: ", nrow(df))

# ------------------------------------------------------------
# 0. Patient-level split assignment
#
# Drawn over the union of every arm cohort of EVERY population.
# The populations overlap heavily: the new-user cohorts are subsets
# of the prevalent-user ones and the ASCVD cohorts are subsets of the
# plain ones. Independent draws per population would routinely put
# the same patient in one setting's training set and another's
# validation set.
# ------------------------------------------------------------
allArmCohortIds <- sort(unique(unlist(lapply(
  names(config$populations),
  function(p) as.integer(armCohortIds(p, config))
))))

allSubjects <- sort(unique(as.numeric(
  df$subjectId[df$cohortDefinitionId %in% allArmCohortIds]
)))

set.seed(config$splitSeed)
trainSubjects <- sample(
  allSubjects,
  size = floor(config$trainFraction * length(allSubjects))
)

message(
  "Split drawn over ", length(allSubjects), " patients across all ",
  length(allArmCohortIds), " arm cohorts: ", length(trainSubjects),
  " train / ", length(allSubjects) - length(trainSubjects), " internal."
)

# ------------------------------------------------------------
# 1. Treatment arm
# ------------------------------------------------------------
cohortIds <- armCohortIds(currentPopulation, config)
armOrder <- armLevels(config)

cat("\nCohort ids for this population:\n")
print(data.frame(
  arm = names(cohortIds),
  cohortDefinitionId = as.integer(cohortIds),
  label = unname(armLabels(config = config)[names(cohortIds)]),
  row.names = NULL
))

presentIds <- sort(unique(df$cohortDefinitionId))
absentIds <- setdiff(as.integer(cohortIds), presentIds)

if (length(absentIds) > 0) {
  stop(
    "The extract has no episodes for cohort id(s) ",
    paste(absentIds, collapse = ", "),
    " (arms: ",
    paste(names(cohortIds)[as.integer(cohortIds) %in% absentIds],
          collapse = ", "),
    ").\nIds present in the extract: ",
    paste(presentIds, collapse = ", "),
    "\nInstantiate the missing cohorts in runStudy.R (createCohort) ",
    "and re-extract."
  )
}

# cohortDefinitionId -> arm code
armOf <- stats::setNames(names(cohortIds), as.character(cohortIds))

df <- df %>%
  dplyr::filter(cohortDefinitionId %in% as.integer(cohortIds)) %>%
  dplyr::mutate(
    W = factor(
      unname(armOf[as.character(cohortDefinitionId)]),
      levels = armOrder
    ),
    subjectId = as.numeric(subjectId),
    cohortStartDate = as.Date(cohortStartDate)
  )

message("After restricting to the four arms: ", nrow(df))
print(table(arm = df$W))

if (anyNA(df$W)) {
  stop("Some episodes could not be mapped to an arm.")
}

# ------------------------------------------------------------
# 2. Derived covariates
#
# priorStatin and priorEzetimibe are binary: 1 if there was any
# exposure in the 365 days before index, 0 otherwise. The extract
# already delivers them that way (inst/sql/CreateFeatures.sql), but
# the coercion below also collapses an older 0-3 intensity extract
# onto the same scale rather than letting an ordinal through under a
# binary name.
# ------------------------------------------------------------
requiredRawColumns <- c(
  "height", "weight", "priorPci", "priorCabg", "priorStatin"
)
absentRaw <- setdiff(requiredRawColumns, names(df))
if (length(absentRaw) > 0) {
  stop(
    "RWD extract is missing columns needed to derive covariates: ",
    paste(absentRaw, collapse = ", ")
  )
}

if ("hba1c_percent" %in% names(df)) {
  df$hba1c <- as.numeric(df$hba1c_percent)
} else if (!"hba1c" %in% names(df)) {
  df$hba1c <- NA_real_
}

if (!"priorEzetimibe" %in% names(df)) {
  stop("RWD extract is missing priorEzetimibe.")
}

priorStatinRaw <- suppressWarnings(as.numeric(df$priorStatin))
if (any(stats::na.omit(priorStatinRaw) > 1)) {
  message(
    "priorStatin arrives with values above 1 (an intensity ordinal); ",
    "collapsing it to binary any/none. Re-run createFeatures to get ",
    "the binary version directly."
  )
}

# ------------------------------------------------------------
# 2a. Height and weight: plausible range BEFORE BMI is derived
#
# features.csv is the only source of these ranges now -- the
# hard-coded limits that used to sit in CreateFeatures.sql are gone,
# so a value outside the range arrives here instead of being dropped
# at extraction where nothing could count it.
#
# It has to happen before the BMI line below, and it cannot wait for
# step 5: height and weight are not model predictors, so they are not
# in numericCandidates and applyPlausibleBounds() there never looks at
# them. A 1.7 cm height recorded in metres would otherwise produce a
# BMI of 242000 and only then be caught by the BMI range, which tells
# you a BMI was implausible but not which measurement was wrong.
#
# Setting them to NA rather than dropping the episode means the
# patient keeps their outcome and every other covariate, and BMI
# becomes missing and is imputed like any other missing predictor.
# ------------------------------------------------------------
rawBounds <- readPlausibleBounds(extra = config$extraPlausibleBounds)

df <- applyPlausibleBounds(
  df,
  bounds = rawBounds,
  columns = c("height", "weight"),
  label = "rwd (raw)"
)
rawImplausibleTable <- attr(df, "implausible")
attr(df, "implausible") <- NULL

df <- df %>%
  dplyr::mutate(
    bmi = dplyr::if_else(
      !is.na(height) & !is.na(weight) & height > 0,
      weight / (height / 100)^2,
      NA_real_
    ),
    priorRevas = dplyr::if_else(priorPci == 1 | priorCabg == 1, 1L, 0L),
    priorStatin = dplyr::if_else(
      is.na(priorStatinRaw), NA_integer_,
      as.integer(priorStatinRaw > 0)
    ),
    priorEzetimibe = dplyr::if_else(
      is.na(suppressWarnings(as.numeric(priorEzetimibe))), NA_integer_,
      as.integer(suppressWarnings(as.numeric(priorEzetimibe)) > 0)
    )
  )

cat("\nPrior lipid-lowering therapy in the 365 days before index:\n")
print(table(
  arm = df$W,
  priorStatin = df$priorStatin,
  useNA = "ifany"
))
print(table(
  arm = df$W,
  priorEzetimibe = df$priorEzetimibe,
  useNA = "ifany"
))

# A new-user population must have none of either. If it does, the
# washout in the cohort definition is not doing what the population
# says it does, and every downstream statement about comparable
# treatment decisions would be wrong.
if (isNewUserPopulation(currentPopulation, config)) {
  nPriorLlt <- sum(
    stats::na.omit(df$priorStatin) > 0
  ) + sum(
    stats::na.omit(df$priorEzetimibe) > 0
  )
  if (nPriorLlt > 0) {
    warning(
      "Population '", currentPopulation, "' is declared new-user, but ",
      nPriorLlt, " episode(s) have prior statin or ezetimibe in the 365 ",
      "days before index. Check the washout in the cohort definition ",
      "and the feature window in CreateFeatures.sql -- they must use ",
      "the same concept set and the same window."
    )
  } else {
    message(
      "New-user population confirmed: no prior statin or ezetimibe in ",
      "any episode."
    )
  }
}

# ------------------------------------------------------------
# 3. Outcomes. Never imputed.
#
# Three of them:
#   ldlAt1Year         the 1-year LDL in mg/dL
#   lnLdlRatio         log(1-year LDL / OBSERVED baseline LDL)
#   lnLdlRatioImputed  the same, with the baseline LDL taken after
#                      imputation -- built in section 9b, because the
#                      imputed baseline does not exist until then
#
# lnLdlRatio is built HERE, before any imputation touches the
# baseline, so its denominator cannot have been invented. A patient
# with no observed baseline LDL has no lnLdlRatio and drops out of
# the lnRatio settings; the whole point of lnLdlRatioImputed is to
# keep that patient, and the two are run as separate settings so the
# difference between them is visible rather than assumed away.
#
# The 1-year LDL itself is never imputed in any of the three. It is
# the thing being predicted, and a patient without it leaves at the
# `derivation` filter below -- that is why there is no "imputed
# outcome" variant of ldlAt1Year to go with the baseline one.
# ------------------------------------------------------------
ldlOutcomeVar <- config$outcomes$ldl$var
ratioOutcomeVar <- config$outcomes$lnRatio$var
ratioImputedOutcomeVar <- config$outcomes$lnRatioImputed$var

if (!ldlOutcomeVar %in% names(df)) {
  stop("Outcome column not found: ", ldlOutcomeVar)
}
if (!"ldl" %in% names(df)) {
  stop("Baseline LDL column 'ldl' not found; lnLdlRatio cannot be built.")
}

# The baseline LDL exactly as extracted, kept for the record and for
# the ratio. `ldl` itself goes on to be range-checked and imputed.
df$ldlBaselineObserved <- suppressWarnings(as.numeric(df$ldl))

ldlBounds <- readPlausibleBounds(
  extra = config$extraPlausibleBounds
)[["ldl"]]

if (!is.null(ldlBounds)) {
  outOfRange <- !is.na(df$ldlBaselineObserved) &
    (df$ldlBaselineObserved < ldlBounds[["lower"]] |
       df$ldlBaselineObserved > ldlBounds[["upper"]])
  if (any(outOfRange)) {
    message(
      "Baseline LDL outside the plausible range for ", sum(outOfRange),
      " episode(s); they get no lnLdlRatio."
    )
    df$ldlBaselineObserved[outOfRange] <- NA_real_
  }
}

df[[ratioOutcomeVar]] <- dplyr::if_else(
  !is.na(df[[ldlOutcomeVar]]) &
    !is.na(df$ldlBaselineObserved) &
    df$ldlBaselineObserved > 0 &
    df[[ldlOutcomeVar]] > 0,
  log(as.numeric(df[[ldlOutcomeVar]]) / df$ldlBaselineObserved),
  NA_real_
)

df$outcomeObserved <- as.integer(!is.na(df[[ldlOutcomeVar]]))
df$ratioObserved <- as.integer(!is.na(df[[ratioOutcomeVar]]))

outcomeByArm <- df %>%
  dplyr::group_by(W) %>%
  dplyr::summarise(
    n = dplyr::n(),
    nLdl = sum(outcomeObserved),
    pctLdl = 100 * mean(outcomeObserved),
    nLnRatio = sum(ratioObserved),
    pctLnRatio = 100 * mean(ratioObserved),
    .groups = "drop"
  )

cat("\nOutcome availability by arm:\n")
cat("  nLdl     = 1-year LDL observed. This is also the n of the\n")
cat("             lnRatioImputed settings, because there the missing\n")
cat("             baseline is imputed rather than a reason to drop.\n")
cat("  nLnRatio = 1-year LDL AND a plausible observed baseline LDL.\n")
cat("             The n of the lnRatio settings.\n")
print(as.data.frame(outcomeByArm), digits = 4, row.names = FALSE)

# The gap between the two is the price of the complete-case
# denominator, per arm. If it differs much by arm, the lnRatio
# settings and the lnRatioImputed settings are not just two analyses
# of the same contrast at two sample sizes -- they are analyses of
# differently-selected populations, and that is the first thing to
# check when they disagree.
baselineGapByArm <- outcomeByArm$pctLdl - outcomeByArm$pctLnRatio
cat("\nPatients kept by imputing the baseline, percentage points by arm:\n")
print(
  data.frame(
    arm = outcomeByArm$W,
    pctLdl = outcomeByArm$pctLdl,
    pctLnRatio = outcomeByArm$pctLnRatio,
    gap = baselineGapByArm,
    row.names = NULL
  ),
  digits = 3, row.names = FALSE
)

if (diff(range(baselineGapByArm)) > 10) {
  warning(
    "Baseline-LDL availability differs by more than 10 percentage ",
    "points across arms, so the lnRatio settings run on a ",
    "differently-selected population in each arm while the ",
    "lnRatioImputed settings do not. Read the two side by side and ",
    "treat a disagreement between them as evidence about that ",
    "selection, not about treatment."
  )
}

# Differential outcome availability across arms biases a model that
# is fitted only on the observed rows, so it is stated rather than
# left in the log.
if (diff(range(outcomeByArm$pctLdl)) > 10) {
  warning(
    "1-year LDL availability differs by more than 10 percentage ",
    "points across arms (",
    paste(sprintf("%s %.1f%%", outcomeByArm$W, outcomeByArm$pctLdl),
          collapse = ", "),
    "). The arm with the most follow-up measurement contributes ",
    "disproportionately to the model."
  )
}

if (diff(range(outcomeByArm$pctLnRatio)) > 10) {
  warning(
    "lnLdlRatio availability differs by more than 10 percentage ",
    "points across arms. The lnRatio settings run on a different ",
    "population from the ldl settings; compare their n before ",
    "comparing their results."
  )
}

# Everything downstream needs the 1-year LDL. The lnRatio settings
# additionally need the baseline, which 07 enforces per predictor set
# because lnLdlRatio is that setting's outcomeVar.
derivation <- df %>% dplyr::filter(!is.na(.data[[ldlOutcomeVar]]))

message(
  "Episodes with an observed 1-year LDL: ", nrow(derivation), " of ", nrow(df)
)
message(
  "Of those, with a usable baseline LDL for lnLdlRatio: ",
  sum(!is.na(derivation[[ratioOutcomeVar]])),
  " (", round(100 * mean(!is.na(derivation[[ratioOutcomeVar]])), 1), "%)"
)

# ------------------------------------------------------------
# 4. Variables the model may use
#
# The union over every active setting built from this population --
# both outcomes, with the setting's exclusions applied. In a new-user
# population that union has no priorStatin and no priorEzetimibe.
# ------------------------------------------------------------
predictorCandidates <- populationPredictorVariables(currentPopulation, config)
numericCandidates <- predictorCandidates$numeric
categoryCandidates <- predictorCandidates$category

cat("\nPredictors this population will fit:\n")
cat("  numeric (", length(numericCandidates), "): ",
    paste(numericCandidates, collapse = ", "), "\n", sep = "")
cat("  category(", length(categoryCandidates), "): ",
    paste(categoryCandidates, collapse = ", "), "\n", sep = "")

absentNumeric <- setdiff(numericCandidates, names(derivation))
absentCategory <- setdiff(categoryCandidates, names(derivation))

if (length(absentNumeric) > 0 || length(absentCategory) > 0) {
  stop(
    "Predictor sets reference columns that the RWD extract does not have:\n",
    "  numeric : ", paste(absentNumeric, collapse = ", "), "\n",
    "  category: ", paste(absentCategory, collapse = ", "), "\n",
    "Either add them to inst/settings/features.csv and re-extract, ",
    "or drop them from predictorSets in 01.config.R."
  )
}

derivation <- derivation %>%
  dplyr::mutate(
    dplyr::across(dplyr::all_of(numericCandidates), as.numeric)
  )

# ------------------------------------------------------------
# 5. Implausible predictor values -> missing
#
# The ranges come from features.csv, so the RWD and the extraction are
# judged against identical bounds. A value outside its range is a
# recording error: it becomes NA and is imputed with everything else.
# No row is deleted for it.
#
# Two things to know when reading lab_implausible.csv.
#
#  - The lab rows will normally read zero, and that is not the whole
#    story. inst/sql/CreateLabBaseline.sql applies the SAME
#    features.csv range
#    at extraction, where it does something this step cannot: it drops
#    the offending MEASUREMENT and falls back to the patient's next
#    valid one inside the two-year window, instead of discarding the
#    patient's value altogether. It also has to run there, because the
#    range is what separates mg/dL from mmol/L before the dominant
#    unit is chosen. How many measurements that removed is in
#    Data/baseline_labs/labCleaningSummary.csv, which is copied into
#    every setting folder below as lab_extraction_cleaning.csv.
#    So: that file counts discarded measurements, this one counts
#    values that reached the model and were rejected, and
#    lab_missingness.csv counts what the imputer then had to invent.
#
#  - height, weight and therefore bmi are the rows that do fire.
#    Nothing screens them before this point any more.
# ------------------------------------------------------------
plausibleBounds <- readPlausibleBounds(extra = config$extraPlausibleBounds)

derivation <- applyPlausibleBounds(
  derivation,
  bounds = plausibleBounds,
  columns = numericCandidates,
  label = "rwd"
)
implausibleTable <- attr(derivation, "implausible")
attr(derivation, "implausible") <- NULL

# The height / weight screen from step 2a ran on every episode, before
# the outcome filter, so its `n` is the larger one. The `dataset`
# column keeps the two apart.
implausibleTable <- dplyr::bind_rows(rawImplausibleTable, implausibleTable)

# What the extraction already rejected, per lab, so the per-feature
# count is complete rather than apparently zero.
#
# Written by R/verifyBaselineLabs.R from the counts
# inst/sql/CreateLabBaseline.sql recorded as it filtered. In 261208
# the filtering happens in SQL, so this file is the only place the
# rejected measurements are counted at all -- they never reach R.
#
# Absent if runStudy.R has not been re-run since, which is a missing
# table and not an error.
labCleaningFile <- file.path(
  rootDataFolder, "baseline_labs", "labCleaningSummary.csv"
)

labCleaningTable <- if (file.exists(labCleaningFile)) {
  tbl <- utils::read.csv(labCleaningFile, stringsAsFactors = FALSE)

  # 261208 renamed these when the window became configurable:
  # nInTwoYearWindow -> nInWindow (the window is labWindowDays now,
  # 365 rather than 730) and nAfterPlausibleRange -> nInRange. Accept
  # either, so a Data folder extracted under 261207 still reads.
  windowCol <- if ("nInWindow" %in% names(tbl)) "nInWindow" else "nInTwoYearWindow"
  rangeCol <- if ("nInRange" %in% names(tbl)) "nInRange" else "nAfterPlausibleRange"

  if (!all(c(windowCol, rangeCol) %in% names(tbl))) {
    stop(
      labCleaningFile, " has none of the expected count columns (",
      "nInWindow / nInRange, or the 261207 names nInTwoYearWindow / ",
      "nAfterPlausibleRange). Columns found: ",
      paste(names(tbl), collapse = ", ")
    )
  }

  tbl$nInWindow <- tbl[[windowCol]]
  tbl$nInRange <- tbl[[rangeCol]]
  tbl$nOutsidePlausibleRange <- tbl$nInWindow - tbl$nInRange
  tbl$population <- currentPopulation

  cat("\nLab measurements rejected at extraction for being outside the\n")
  cat("features.csv range (these never reach the model):\n")
  print(
    tbl[, intersect(
      c("labName", "windowDays", "plausibleLower", "plausibleUpper",
        "nInWindow", "nOutsidePlausibleRange", "nBaselineEpisodes"),
      names(tbl)
    )],
    row.names = FALSE
  )
  tbl
} else {
  message(
    "Not found: ", labCleaningFile,
    " -- the per-lab extraction rejection counts are not available. ",
    "Re-run createFeatures() and verifyBaselineLabs() in runStudy.R ",
    "to produce it."
  )
  NULL
}

if (!is.null(implausibleTable) && nrow(implausibleTable) > 0) {
  implausibleTable$population <- currentPopulation
  cat("\nValues outside the plausible range, set to missing:\n")
  if (any(implausibleTable$nImplausible > 0)) {
    print(
      implausibleTable[implausibleTable$nImplausible > 0,
                       c("dataset", "variable", "lower", "upper",
                         "nImplausible", "n")],
      row.names = FALSE
    )
  } else {
    cat("  none\n")
  }
}

# ------------------------------------------------------------
# 6. Categorical predictors: complete case
#
# These are not imputed. A categorical predictor is either recorded
# or the episode leaves.
# ------------------------------------------------------------
derivation <- derivation %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(categoryCandidates), ~ as.factor(as.character(.x))
    )
  )

categoryMissing <- colSums(is.na(derivation[categoryCandidates]))
if (any(categoryMissing > 0)) {
  cat("\nMissing categorical predictors (these episodes are dropped):\n")
  print(categoryMissing[categoryMissing > 0])
}

nBeforeCat <- nrow(derivation)
derivation <- derivation %>%
  dplyr::filter(!dplyr::if_any(dplyr::all_of(categoryCandidates), is.na))

if (nrow(derivation) < nBeforeCat) {
  message(
    "Dropped ", nBeforeCat - nrow(derivation),
    " episodes with a missing categorical predictor."
  )
}

# ------------------------------------------------------------
# 7. Apply the patient-level split drawn in step 0
#
# Applied before imputation, so none of it can leak across the split.
# ------------------------------------------------------------
train <- derivation %>% dplyr::filter(subjectId %in% trainSubjects)
internalTest <- derivation %>% dplyr::filter(!subjectId %in% trainSubjects)

stopifnot(
  length(intersect(unique(train$subjectId), unique(internalTest$subjectId))) == 0
)

cat("\n  train   : ", nrow(train), " episodes / ",
    length(unique(train$subjectId)), " patients\n", sep = "")
cat("  internal: ", nrow(internalTest), " episodes / ",
    length(unique(internalTest$subjectId)), " patients\n\n", sep = "")

if (nrow(train) == 0) {
  message(
    "Population '", currentPopulation,
    "' has no training episodes; every setting built from it is skipped."
  )
} else {

# ------------------------------------------------------------
# 8. Missingness BEFORE imputation
#
# This is the table that says how many values the bagged-tree imputer
# invents, per variable per arm. Implausible values have already been
# turned into NA at this point, so the count includes them -- which is
# the honest number, because that is what gets imputed.
# ------------------------------------------------------------
missingTrain <- missingnessByArm(
  train, numericCandidates, armVar = "W",
  label = "train", stage = "before imputation"
)
missingInternal <- missingnessByArm(
  internalTest, numericCandidates, armVar = "W",
  label = "internal", stage = "before imputation"
)

missingTable <- dplyr::bind_rows(missingTrain, missingInternal)
missingTable$population <- currentPopulation

cat("=== Missing numeric predictors BEFORE imputation (train, overall) ===\n")
cat("These are the values the bagged-tree imputer will invent.\n")
print(
  missingTable %>%
    dplyr::filter(dataset == "train", arm == "Overall") %>%
    dplyr::select(variable, n, nMissing, percentMissing) %>%
    dplyr::arrange(dplyr::desc(percentMissing)) %>%
    as.data.frame(),
  digits = 3, row.names = FALSE
)

cat("\n=== Same, by arm (train) ===\n")
print(
  missingTable %>%
    dplyr::filter(dataset == "train", arm != "Overall") %>%
    dplyr::select(arm, variable, n, nMissing, percentMissing) %>%
    tidyr::pivot_wider(
      id_cols = variable,
      names_from = arm,
      values_from = percentMissing
    ) %>%
    as.data.frame(),
  digits = 3, row.names = FALSE
)

# ------------------------------------------------------------
# 9. Bagged-tree imputation of the numeric predictors
#
# Fitted on the training predictors only and applied unchanged
# everywhere else. Neither outcome enters it, and neither outcome is
# ever imputed.
# ------------------------------------------------------------
predictorBase <- c(numericCandidates, categoryCandidates)
missingRate <- vapply(train[numericCandidates], function(x) mean(is.na(x)), numeric(1))

if (any(missingRate > 0)) {

  if (!requireNamespace("recipes", quietly = TRUE)) {
    stop("Package 'recipes' is required for bagged-tree imputation.")
  }

  set.seed(4271)

  bagRecipe <- recipes::recipe(~ ., data = train[predictorBase]) %>%
    recipes::step_impute_bag(dplyr::all_of(numericCandidates), trees = 25)

  bagImputer <- recipes::prep(
    bagRecipe, training = train[predictorBase], retain = TRUE
  )

  trainImputed <- recipes::bake(bagImputer, new_data = train[predictorBase])
  train[names(trainImputed)] <- trainImputed

  internalImputed <- recipes::bake(
    bagImputer, new_data = internalTest[predictorBase]
  )
  internalTest[names(internalImputed)] <- internalImputed

} else {
  bagImputer <- NULL
  message("No missing numeric predictors in train; imputation skipped.")
}

remainingTrain <- colSums(is.na(train[predictorBase]))
remainingInternal <- colSums(is.na(internalTest[predictorBase]))

if (any(remainingTrain > 0) || any(remainingInternal > 0)) {
  print(remainingTrain[remainingTrain > 0])
  print(remainingInternal[remainingInternal > 0])
  stop(
    "Missing predictor values remain after imputation. ",
    "model.matrix() would silently drop these rows."
  )
}

# The outcomes must NOT have been touched. ldlAt1Year is the thing
# being predicted and nothing above may have invented one; lnLdlRatio
# was built from the pre-imputation snapshot in section 3, so the
# imputer cannot have reached its denominator either.
stopifnot(!any(is.na(train[[ldlOutcomeVar]])))
stopifnot(identical(
  train[[ratioOutcomeVar]],
  dplyr::if_else(
    !is.na(train$ldlBaselineObserved) & train$ldlBaselineObserved > 0 &
      train[[ldlOutcomeVar]] > 0,
    log(as.numeric(train[[ldlOutcomeVar]]) / train$ldlBaselineObserved),
    NA_real_
  )
))

# ------------------------------------------------------------
# 9b. The imputed-baseline ratio outcome
#
# log(1-year LDL / baseline LDL) again, but with the denominator read
# off the baseline LDL AFTER imputation. For a patient whose baseline
# was recorded and in range this is the same number as lnLdlRatio --
# step_impute_bag() leaves observed values alone -- so the two
# outcomes differ only on the patients lnLdlRatio drops, which is
# exactly the comparison the two settings exist to make.
#
# Built here and not in section 3 because the imputed baseline does
# not exist until section 9. Fitted on train and applied to internal
# by the same imputer, so no information crosses the split.
#
# The imputer never saw an outcome -- the recipe is built on
# train[predictorBase] and ldlAt1Year is not in it -- so the invented
# denominator is a function of the other covariates only. That is
# what keeps this from being an outcome regressed on itself. It is
# still a partly synthetic outcome, and the error in the denominator
# propagates into it; compare the two settings rather than picking
# one.
# ------------------------------------------------------------
if (!"ldl" %in% numericCandidates) {
  message(
    "Baseline LDL is not an active predictor, so it is never imputed ",
    "and ", ratioImputedOutcomeVar, " cannot be built. The ",
    "lnRatioImputed settings will have no outcome column and are ",
    "skipped. Add 'ldl' to an active predictor set to enable them."
  )
} else {

  addImputedRatio <- function(data, label) {
    baseline <- suppressWarnings(as.numeric(data$ldl))
    y <- as.numeric(data[[ldlOutcomeVar]])

    data[[ratioImputedOutcomeVar]] <- dplyr::if_else(
      !is.na(baseline) & baseline > 0 & !is.na(y) & y > 0,
      log(y / baseline),
      NA_real_
    )

    nObserved <- sum(!is.na(data[[ratioOutcomeVar]]))
    nImputedRatio <- sum(!is.na(data[[ratioImputedOutcomeVar]]))

    message(sprintf(
      "  %-10s lnLdlRatio n=%d  ->  lnLdlRatioImputed n=%d (+%d on an imputed baseline)",
      label, nObserved, nImputedRatio, nImputedRatio - nObserved
    ))

    # Where both exist they must agree: an observed, in-range baseline
    # is carried through imputation untouched. If this fires, the
    # imputer overwrote values it was supposed to leave alone and the
    # two ratio outcomes are no longer the same quantity on different
    # populations.
    both <- !is.na(data[[ratioOutcomeVar]]) &
      !is.na(data[[ratioImputedOutcomeVar]])
    if (any(both)) {
      worst <- max(abs(
        data[[ratioOutcomeVar]][both] - data[[ratioImputedOutcomeVar]][both]
      ))
      if (worst > 1e-8) {
        warning(
          label, ": the two ratio outcomes disagree by up to ",
          signif(worst, 3),
          " on patients whose baseline LDL was observed. They should be ",
          "identical there -- imputation must not change an observed ",
          "value. Check step_impute_bag() in section 9."
        )
      }
    }

    data
  }

  cat("\nRatio outcome, observed vs imputed denominator:\n")
  train <- addImputedRatio(train, "train")
  internalTest <- addImputedRatio(internalTest, "internal")
}

# ------------------------------------------------------------
# 10. Harmonize factor levels across train / internal
# ------------------------------------------------------------
for (v in categoryCandidates) {
  lev <- sort(unique(c(
    as.character(train[[v]]), as.character(internalTest[[v]])
  )))
  train[[v]] <- factor(as.character(train[[v]]), levels = lev)
  internalTest[[v]] <- factor(as.character(internalTest[[v]]), levels = lev)
}

# Arm stays a factor on the configured level order everywhere.
train$W <- factor(as.character(train$W), levels = armOrder)
internalTest$W <- factor(as.character(internalTest$W), levels = armOrder)

# ------------------------------------------------------------
# 11. Balance, counts, and the per-setting write
# ------------------------------------------------------------
pairwiseBalance <- function(data, label) {

  vars <- c(categoryCandidates, numericCandidates)
  rows <- list()

  for (pair in armPairs(config)) {
    sub <- data[as.character(data$W) %in% c(pair[["control"]], pair[["treated"]]), ]
    if (nrow(sub) < 10) next

    for (v in vars) {
      rows[[length(rows) + 1]] <- data.frame(
        dataset = label,
        control = pair[["control"]],
        treated = pair[["treated"]],
        variable = v,
        smd = standardisedMeanDifference(sub[[v]], as.character(sub$W)),
        stringsAsFactors = FALSE
      )
    }
  }

  dplyr::bind_rows(rows)
}

countsFor <- function(trainData, internalData) {

  nonMissing <- function(column) {
    vapply(
      list(trainData, internalData),
      function(d) {
        if (!column %in% names(d)) return(NA_integer_)
        sum(!is.na(d[[column]]))
      },
      integer(1)
    )
  }

  # Every setting's folder gets all three, because the whole point of
  # running lnRatio beside lnRatioImputed is the difference between
  # nLnRatio and nLnRatioImputed -- and a reader looking at one
  # setting's folder has to be able to see it without opening another.
  data.frame(
    dataset = c("train", "internal"),
    nEpisodes = c(nrow(trainData), nrow(internalData)),
    nPatients = c(
      length(unique(trainData$subjectId)),
      length(unique(internalData$subjectId))
    ),
    nLdlAt1Year = nonMissing(ldlOutcomeVar),
    nLnRatio = nonMissing(ratioOutcomeVar),
    nLnRatioImputed = nonMissing(ratioImputedOutcomeVar),
    t(vapply(
      list(trainData, internalData),
      function(d) vapply(armOrder, function(a) sum(d$W == a), numeric(1)),
      numeric(length(armOrder))
    )),
    row.names = NULL
  )
}

emptyArmsTrain <- armOrder[
  vapply(armOrder, function(a) sum(train$W == a), numeric(1)) == 0
]

balance <- pairwiseBalance(train, "train")

worst <- balance %>%
  dplyr::group_by(control, treated) %>%
  dplyr::summarise(maxSmd = max(smd, na.rm = TRUE), .groups = "drop")

for (settingName in settingNamesHere) {

  setting <- config$settings[[settingName]]
  outcomeSpec <- settingOutcome(settingName, config)

  useSetting(settingName)

  cat("\n--- Setting ", settingName, ": ", setting$label, " ---\n", sep = "")
  cat("  outcome: ", outcomeSpec$var, "  (", outcomeSpec$label, ")\n", sep = "")

  counts <- countsFor(train, internalTest)
  counts$setting <- settingName
  counts$population <- currentPopulation
  counts$outcomeVar <- outcomeSpec$var
  print(counts)
  saveTable(counts, "rwd_population_counts")

  # Every table that documents the data is written into every
  # setting's folder, because a setting's folder has to stand on its
  # own when the results are read months later.
  saveTable(missingTable, "lab_missingness")
  if (!is.null(implausibleTable) && nrow(implausibleTable) > 0) {
    saveTable(implausibleTable, "lab_implausible")
  }

  # The third leg of the plausible-range accounting: how many lab
  # MEASUREMENTS inst/sql/CreateLabBaseline.sql discarded at
  # extraction for
  # being outside the features.csv range, per lab. Without this the
  # lab rows of lab_implausible.csv read zero and look like nothing
  # was ever rejected, when in fact the rejection happened one step
  # earlier where a fallback measurement was still available.
  if (!is.null(labCleaningTable)) {
    saveTable(labCleaningTable, "lab_extraction_cleaning")
  }

  outcomeTable <- as.data.frame(outcomeByArm)
  outcomeTable$population <- currentPopulation
  outcomeTable$setting <- settingName
  saveTable(outcomeTable, "outcome_availability")

  if (length(emptyArmsTrain) > 0) {
    message(
      "Setting ", settingName,
      " has no training episodes for arm(s) ",
      paste(emptyArmsTrain, collapse = ", "),
      "; it cannot support a four-arm model and is skipped."
    )
    next
  }

  balanceOut <- balance
  balanceOut$setting <- settingName
  saveTable(balanceOut, "arm_balance_pairwise")

  cat("Largest standardised mean difference, by arm pair:\n")
  print(as.data.frame(worst), digits = 3, row.names = FALSE)

  if (any(worst$maxSmd > 0.1, na.rm = TRUE)) {
    message(
      "Arm pairs with an SMD above 0.1 in setting ", settingName,
      ". Nothing is matched or weighted, so every one of these ",
      "differences has to be absorbed by the covariates inside the ",
      "outcome model. Read arm_balance_pairwise.csv before reporting ",
      "a contrast."
    )
  }

  info <- list(
    setting = settingName,
    settingLabel = setting$label,
    population = currentPopulation,
    newUser = isNewUserPopulation(currentPopulation, config),
    outcome = setting$outcome,
    outcomeVar = outcomeSpec$var,
    estimand = estimandSuffix,
    arms = armOrder,
    armReference = config$armReference,
    cohortIds = cohortIds,
    numericCandidates = numericCandidates,
    categoryCandidates = categoryCandidates,
    plausibleBounds = plausibleBounds,
    treatmentVar = config$treatmentVar,
    factorLevels = lapply(train[categoryCandidates], levels),
    counts = counts,
    missingness = missingTable
  )

  saveRDS(train, file.path(dataFolder, "rwd_train.rds"))
  saveRDS(internalTest, file.path(dataFolder, "rwd_internal.rds"))
  saveRDS(info, file.path(dataFolder, "rwd_preprocess_info.rds"))
  if (!is.null(bagImputer)) {
    saveRDS(bagImputer, file.path(dataFolder, "rwd_bagged_imputer.rds"))
  }

  if (requireNamespace("tableone", quietly = TRUE)) {
    tab <- tableone::CreateTableOne(
      vars = c(categoryCandidates, numericCandidates),
      data = train,
      strata = "W",
      test = FALSE
    )
    saveTable(
      as.data.frame(print(tab, smd = TRUE, printToggle = FALSE)) %>%
        tibble::rownames_to_column("variable"),
      "baseline_rwd_train"
    )
  }
}

}   # end of the "train has rows" guard

useSetting(NULL)

message("RWD preprocessing done for population '", currentPopulation, "'.")

}   # end of the "has active settings" guard
