# ============================================================
# run_analysis.R
# Driver for the 261207 analysis.
#
# Prerequisites
#   1. runStudy.R has been run against the OMOP CDM, so
#      Data/analysis_cohort_<estimand>.rds exists and contains all
#      SIXTEEN arm cohorts (four arms x four cohort sets).
#
# Run from the project root (the folder holding LLT-HTE.Rproj):
#   source("code/run_analysis.R")
#
# What runs, and in what order
#
#   per POPULATION (4 of them: prevalent/new-user x plain/ASCVD)
#     02.rwd_preprocessing.R
#        One dataset per population, written into the folder of every
#        setting built from it. All three outcome columns are
#        written; the setting picks one.
#
#   per SETTING (12 of them: 4 populations x 3 outcomes)
#     03.rct_preprocessing.R   RACING, aligned to this setting
#     07.model_comparison.R    STEP 1
#     07b.contrast.R           bridge
#     08.calibration.R         STEP 2a
#     09.survival.R            STEP 2b (RACING only)
#     07c.optimalTherapy.R     STEP 2c
#
# The outcome is a property of the setting, not a global. This file
# sets analysisConfig$outcomeVar before sourcing anything for a
# setting, and every downstream script reads config$outcomeVar at its
# top, so none of them needs to know the outcome registry exists.
#
# Nothing is pooled across settings. The populations overlap heavily
# -- the new-user cohorts are subsets of the prevalent-user ones, the
# ASCVD cohorts subsets of the plain ones -- and the outcomes are on
# different scales, so the cross-setting summaries at the bottom put
# headline numbers side by side and nothing more. The one pair meant
# to be read against each other is lnRatio vs lnRatioImputed within
# a population: same contrast, same scale, different handling of a
# missing baseline LDL.
#
# To change what runs, edit code/01.config.R:
#   activeSettings        which of the twelve settings
#   activePredictorSets   which predictor sets
#   activeLearners        which learners
#   selectionMetric       how Step 1 picks the winner
#   benefitPair           the primary contrast handed to Step 2
# ============================================================

source("code/00.setup.R")
source("code/01.config.R")
source("code/04.designMatrix.R")
source("code/05.learners.R")
source("code/06.metrics.R")
source("code/06b.armMetrics.R")

t0 <- Sys.time()

config <- analysisConfig

settingNames <- intersect(config$activeSettings, names(config$settings))
if (length(settingNames) == 0) {
  stop("activeSettings does not match any entry of analysisConfig$settings.")
}

populationsNeeded <- unique(vapply(
  config$settings[settingNames], function(s) s$population, character(1)
))

cat("\n############################################################\n")
cat("261207 - four-arm LDL response model\n")
cat("############################################################\n")
print(data.frame(
  setting = settingNames,
  population = vapply(config$settings[settingNames],
                      function(s) s$population, character(1)),
  outcome = vapply(config$settings[settingNames],
                   function(s) s$outcome, character(1)),
  outcomeVar = vapply(settingNames,
                      function(s) settingOutcome(s, config)$var, character(1)),
  newUser = vapply(config$settings[settingNames],
                   function(s) isNewUserPopulation(s$population, config),
                   logical(1)),
  row.names = NULL
))

# ------------------------------------------------------------
# Preprocessing, once per population
# ------------------------------------------------------------
for (pop in populationsNeeded) {
  cat("\n##### RWD preprocessing - population ", pop, " #####\n", sep = "")
  currentPopulation <- pop
  popResult <- try(source("code/02.rwd_preprocessing.R"), silent = FALSE)
  if (inherits(popResult, "try-error")) {
    message(
      "Population ", pop, " failed in 02: ",
      conditionMessage(attr(popResult, "condition")),
      "\nEvery setting built from it will be skipped."
    )
  }
}

rm(currentPopulation)

# ------------------------------------------------------------
# Everything else, once per setting
# ------------------------------------------------------------
completed <- character(0)
skipped <- list()

for (settingName in settingNames) {

  useSetting(settingName)

  # The outcome of this setting. Every downstream script reads
  # config$outcomeVar at its top, so setting it here is the whole of
  # the plumbing.
  outcomeSpec <- settingOutcome(settingName, config)
  analysisConfig$outcomeVar <- outcomeSpec$var
  config <- analysisConfig

  if (!file.exists(file.path(dataFolder, "rwd_train.rds"))) {
    message(
      "\nSetting ", settingName,
      " has no training data (02 skipped it); the rest is skipped too."
    )
    skipped[[settingName]] <- "no training data from 02"
    next
  }

  cat("\n\n############################################################\n")
  cat("SETTING ", settingName, " - ",
      config$settings[[settingName]]$label, "\n", sep = "")
  cat("  population : ", config$settings[[settingName]]$population,
      "  (new user: ",
      isNewUserPopulation(config$settings[[settingName]]$population, config),
      ")\n", sep = "")
  cat("  outcome    : ", outcomeSpec$var, " - ", outcomeSpec$label, "\n", sep = "")
  cat("############################################################\n")

  stepResult <- try({

    cat("\n##### RACING (external validation) #####\n")
    source("code/03.rct_preprocessing.R")

    cat("\n##### STEP 1 - response prediction model #####\n")
    source("code/07.model_comparison.R")

    cat("\n##### Bridge - contrasts for the HTE framework #####\n")
    source("code/07b.contrast.R")

    cat("\n##### STEP 2a - calibration for benefit #####\n")
    source("code/08.calibration.R")

    # 09.survival.R reads hte_best_by_population.rds and assumes
    # every entry carries a RACING dataset -- in 261106 every entry
    # was the same trial under a different RWD population, so it
    # always did. Here the entries are CONTRASTS, and RACING
    # randomized only two of the four arms, so a contrast such as
    # moderate-mono vs high+ezetimibe has no RACING rows at all and
    # would stop the script for every contrast, not just its own.
    #
    # 09 is used unchanged, so the narrowing happens here: it sees
    # only the contrasts it can actually run, and the full set is
    # restored afterwards from the canonical copy 07b wrote.
    byPopulationFile <- file.path(dataFolder, "hte_best_by_population.rds")
    allContrastsFile <- file.path(dataFolder, "hte_contrasts_all.rds")
    racingContrastsFile <- file.path(dataFolder, "hte_contrasts_racing.rds")

    racingContrasts <- readRDS(racingContrastsFile)

    if (length(racingContrasts) == 0) {
      message(
        "No contrast has a RACING dataset in setting ", settingName,
        "; the survival analysis is skipped."
      )
    } else {
      cat("\n##### STEP 2b - survival in RACING #####\n")

      saveRDS(racingContrasts, byPopulationFile)

      survivalResult <- try(source("code/09.survival.R"), silent = FALSE)

      # Restore whether 09 succeeded or not, so the folder is never
      # left holding the narrowed file.
      saveRDS(readRDS(allContrastsFile), byPopulationFile)

      if (inherits(survivalResult, "try-error")) {
        stop(conditionMessage(attr(survivalResult, "condition")))
      }
    }

    cat("\n##### STEP 2c - optimal-therapy validation #####\n")
    source("code/07c.optimalTherapy.R")

    TRUE
  }, silent = FALSE)

  if (inherits(stepResult, "try-error")) {
    message(
      "\nSetting ", settingName, " failed: ",
      conditionMessage(attr(stepResult, "condition"))
    )
    skipped[[settingName]] <- conditionMessage(attr(stepResult, "condition"))
    next
  }

  completed <- c(completed, settingName)
}

# Leave the global config as it was found.
analysisConfig$outcomeVar <- config$outcomes$ldl$var
useSetting(NULL)

# ------------------------------------------------------------
# Cross-setting summary
#
# Side by side only. The populations overlap and the two outcomes are
# on different scales, so nothing here is pooled and no difference
# between two rows is a contrast between two patient groups.
# ------------------------------------------------------------
collect <- function(fileName) {
  rows <- list()
  for (settingName in completed) {
    path <- file.path(rootOutputFolder, settingName, "table", fileName)
    if (!file.exists(path)) next
    row <- utils::read.csv(path, stringsAsFactors = FALSE)
    if (!"setting" %in% names(row)) row$setting <- settingName
    rows[[settingName]] <- row
  }
  if (length(rows) == 0) return(NULL)
  dplyr::bind_rows(rows)
}

writeSummary <- function(data, fileName) {
  if (is.null(data)) return(invisible(NULL))
  utils::write.csv(
    data, file.path(rootOutputFolder, fileName), row.names = FALSE
  )
  message("Saved: ", file.path(rootOutputFolder, fileName))
}

step1All <- collect("step1_best_model.csv")
if (!is.null(step1All)) {
  writeSummary(step1All, "summary_step1_best_models.csv")
  cat("\n=== Step 1 winner in each setting ===\n")
  cat("rmseOwn is on the scale of that setting's outcome, so it is NOT\n")
  cat("comparable between an ldl row and an lnRatio row.\n")
  print(
    step1All %>%
      dplyr::filter(dataset == config$selectionDataset) %>%
      dplyr::select(
        dplyr::any_of(c(
          "setting", "population", "outcome", "predictorSet", "learner",
          "n", "rmseOwn", "maeOwn", "r2Own", "rmseWorstArm"
        ))
      ) %>%
      as.data.frame(),
    digits = 4, row.names = FALSE
  )
}

writeSummary(collect("lab_missingness.csv"), "summary_lab_missingness.csv")
writeSummary(collect("outcome_availability.csv"), "summary_outcome_availability.csv")
writeSummary(collect("arm_balance_pairwise.csv"), "summary_arm_balance.csv")

optimalAll <- collect("optimal_therapy_benefit.csv")
if (!is.null(optimalAll)) {
  writeSummary(optimalAll, "summary_optimal_therapy.csv")
  cat("\n=== Optimal-therapy benefit in each setting ===\n")
  print(as.data.frame(optimalAll), digits = 3, row.names = FALSE)
}

writeSummary(collect("survival_main.csv"), "summary_survival_main.csv")
writeSummary(collect("contrast_summary.csv"), "summary_contrasts.csv")

cat("\n############################################################\n")
cat("Completed settings: ",
    if (length(completed) == 0) "none" else paste(completed, collapse = ", "),
    "\n", sep = "")

if (length(skipped) > 0) {
  cat("Skipped:\n")
  for (nm in names(skipped)) {
    cat("  ", nm, ": ", skipped[[nm]], "\n", sep = "")
  }
}

cat(
  "Finished in ",
  round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
  " minutes.\n",
  "Per-setting output: ", rootOutputFolder, "/<setting>/\n",
  "Cross-setting summaries: ", rootOutputFolder, "/summary_*.csv\n",
  sep = ""
)
cat("############################################################\n")
