# ============================================================
# run_step2.R
#
# Re-run Step 2 with a model of your choosing, WITHOUT refitting
# anything.
#
# 07.model_comparison.R already fitted every learner on every
# predictor set and saved them all, together with the datasets and
# the per-arm predictions, in
#
#   Data/<setting>/hte_step1_results.rds
#
# so swapping which one Step 2 uses needs no model fitting at all.
# This file rebuilds hte_step1_best.rds from that archive for the
# model you name, then runs the Step 2 chain:
#
#   07b.contrast.R   bridge: four arms -> one binary contrast
#   08.calibration.R calibration for benefit (drug pair)
#   09.survival.R    RACING clinical outcomes
#   07c.optimalTherapy.R   four-arm optimal therapy
#
# HOW TO USE
#
#   1. Edit the block marked CHOOSE below.
#   2. source("code/run_step2.R") from the project root.
#
# To see what is available first:
#
#   read.csv("output/<setting>/model/model_index.csv")
#
# which lists every predictorSet x learner that fitted, with the
# internal-validation rmseOwn that the automatic criterion ranked
# them on, and which one won.
#
# THE OTHER WAY. If you want a chosen model to be used by a FULL run
# of run_analysis.R, set analysisConfig$step1Override in 01.config.R
# instead. That refits everything but hands Step 2 the model you
# name. Use this file when Step 1 has already run and you only want
# to change the handover.
#
# WHAT THIS DOES NOT DO. It does not re-score anything. The model
# comparison table, and the fact that some other model scored best,
# are left exactly as 07 wrote them -- so the record still shows that
# this model was picked rather than won.
# ============================================================

source("code/00.setup.R")
source("code/01.config.R")
source("code/04.designMatrix.R")
source("code/05.learners.R")
source("code/06.metrics.R")
source("code/06b.armMetrics.R")

# ------------------------------------------------------------
# CHOOSE
#
# One row per setting you want to re-run. predictorSet and learner
# must name a combination that 07 actually fitted; set them to NA to
# keep whichever model 07 selected for that setting.
# ------------------------------------------------------------
step2Plan <- data.frame(
  setting      = c("ascvd_ldl"),
  predictorSet = c("allFeatures"),
  learner      = c("t_ridge_spline"),
  stringsAsFactors = FALSE
)

# Which parts of Step 2 to run.
runContrast <- TRUE
runCalibration <- TRUE
runSurvival <- TRUE
runOptimalTherapy <- TRUE

# ------------------------------------------------------------
# WHERE THIS WRITES
#
# NULL for both: write in place, over the main run's output. That is
# what you want when the re-run IS the analysis.
#
# Set them to keep the two apart -- which is usually what you want
# when trying a different model, because otherwise the figures and
# tables of the automatic winner are silently replaced by a
# hand-picked model's, under the same file names.
#
#   step2OutputRoot <- "./output_step2"
#   step2DataRoot   <- "./Data_step2"
#
# The two move together. Redirecting the output but not the data
# would leave hte_best.rds and friends overwriting the main run's,
# so 08 and 09 in a LATER main run would read a contrast built from
# the wrong model. If you set one, set both.
#
# Step 2 needs exactly two files from the original Data/<setting>/,
# and they are copied in, not moved:
#
#   hte_step1_results.rds    every fit 07 archived
#   rwd_preprocess_info.rds  arm order and factor levels
#
# Everything else under Data/<setting>/ -- hte_best.rds,
# hte_contrasts_*.rds, hte_calibration.rds, hte_survival.rds --
# Step 2 writes itself, so it lands in the new folder and the
# original is untouched.
# ------------------------------------------------------------
step2OutputRoot <- NULL
step2DataRoot <- NULL

# ============================================================

config <- analysisConfig

if (xor(is.null(step2OutputRoot), is.null(step2DataRoot))) {
  stop(
    "Set step2OutputRoot and step2DataRoot together, or neither.\n",
    "Redirecting only one of them leaves Step 2 reading from one run ",
    "and writing into another."
  )
}

isolatedRun <- !is.null(step2OutputRoot)

#' Point the folders at this setting, optionally in a separate run.
#'
#' useSetting() repoints dataFolder and outputFolder at
#' rootDataFolder / rootOutputFolder, which 00.setup.R fixed at
#' ./Data and ./output. Assigning the roots first is what redirects
#' it, and they are restored at the end so a later source() of
#' run_analysis.R in the same session is not affected.
useStep2Setting <- function(settingName) {

  if (!isolatedRun) {
    useSetting(settingName)
    return(invisible(NULL))
  }

  originalData <- file.path(rootDataFolder, settingName)

  rootDataFolder <<- step2DataRoot
  rootOutputFolder <<- step2OutputRoot
  useSetting(settingName)

  # The two inputs Step 2 cannot produce for itself.
  for (f in c("hte_step1_results.rds", "rwd_preprocess_info.rds")) {
    source_ <- file.path(originalData, f)
    target <- file.path(dataFolder, f)

    if (!file.exists(source_)) {
      stop(
        "Not found: ", source_,
        "\nStep 2 needs it from the main run. Has 07 run for setting ",
        settingName, "?"
      )
    }

    # Copy once. A re-run that already has it keeps the copy, so a
    # large archive is not re-copied on every pass.
    if (!file.exists(target) ||
        file.mtime(source_) > file.mtime(target)) {
      file.copy(source_, target, overwrite = TRUE)
      cat("  copied ", f, " from ", originalData, "\n", sep = "")
    }
  }

  invisible(NULL)
}

#' Rebuild hte_step1_best.rds for one named model.
#'
#' Reads the archive 07 wrote and reassembles exactly the object
#' 07b.contrast.R expects, with the chosen fit in place of the
#' selected one. Nothing is refitted; the arm predictions were
#' already computed and stored per learner per dataset.
selectStep1Model <- function(predictorSetName, learnerName) {

  resultsFile <- file.path(dataFolder, "hte_step1_results.rds")
  bestFile <- file.path(dataFolder, "hte_step1_best.rds")

  if (!file.exists(resultsFile)) {
    stop(
      "Not found: ", resultsFile,
      "\nRun 07.model_comparison.R for this setting first -- there is ",
      "nothing to select from."
    )
  }

  step1 <- readRDS(resultsFile)
  previous <- if (file.exists(bestFile)) readRDS(bestFile) else NULL

  fitKey <- paste(predictorSetName, learnerName, "fit", sep = "|")
  fitEntry <- step1$results[[fitKey]]
  ctx <- step1$setContext[[predictorSetName]]

  if (is.null(fitEntry) || is.null(fitEntry$fit) || is.null(ctx)) {
    available <- grep("\\|fit$", names(step1$results), value = TRUE)
    available <- sub("\\|fit$", "", available)
    stop(
      "No stored fit for '", predictorSetName, " / ", learnerName,
      "' in setting ", currentSetting,
      ".\nAvailable:\n  ", paste(available, collapse = "\n  ")
    )
  }

  fit <- fitEntry$fit

  armOutcomes <- list()
  optimalArm <- list()
  for (dsName in c("train", "internalTest", "racing")) {
    entry <- step1$results[[
      paste(predictorSetName, learnerName, dsName, sep = "|")
    ]]
    if (is.null(entry)) next
    armOutcomes[[dsName]] <- entry$armOutcomes
    optimalArm[[dsName]] <- entry$optimalArm
  }

  if (length(armOutcomes) == 0) {
    stop(
      "'", predictorSetName, " / ", learnerName,
      "' has a stored fit but no stored arm predictions, so Step 2 ",
      "has nothing to build a contrast from. Re-run 07 for this setting."
    )
  }

  metrics <- step1$metrics[
    step1$metrics$predictorSet == predictorSetName &
      step1$metrics$learner == learnerName, , drop = FALSE
  ]

  settingSpec <- config$settings[[currentSetting]]
  outcomeSpec <- settingOutcome(currentSetting, config)
  info <- readRDS(file.path(dataFolder, "rwd_preprocess_info.rds"))

  internalRow <- metrics[metrics$dataset == config$selectionDataset, ]

  bestModel <- list(
    setting = currentSetting,
    settingLabel = settingSpec$label,
    population = settingSpec$population,
    outcome = settingSpec$outcome,
    outcomeVar = outcomeSpec$var,
    outcomeSpec = outcomeSpec,
    selection = list(
      metric = config$selectionMetric,
      dataset = config$selectionDataset,
      value = if (nrow(internalRow) > 0) {
        internalRow[[config$selectionMetric]][1]
      } else {
        NA_real_
      }
    ),
    predictorSetName = predictorSetName,
    predictorSet = ctx$predictorSet,
    learnerName = learnerName,
    learnerSpec = learnerRegistry[[learnerName]],
    arms = info$arms,
    armReference = info$armReference,
    fit = fit,
    designSpec = fit$designSpec,
    data = ctx$data,
    armOutcomes = armOutcomes,
    optimalArm = optimalArm,
    metrics = metrics,
    # So nothing downstream, and nobody reading the folder later,
    # can mistake this for the model that won Step 1.
    selectedBy = "run_step2.R",
    selectedAt = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )

  saveRDS(bestModel, bestFile)

  cat("  previous : ",
      if (is.null(previous)) "none" else
        paste0(previous$predictorSetName, " / ", previous$learnerName),
      "\n", sep = "")
  cat("  now using: ", predictorSetName, " / ", learnerName, "\n", sep = "")
  cat("  datasets : ", paste(names(armOutcomes), collapse = ", "), "\n", sep = "")

  invisible(bestModel)
}

originalRootData <- rootDataFolder
originalRootOutput <- rootOutputFolder

if (isolatedRun) {
  cat("
Isolated Step 2 run
")
  cat("  data  : ", step2DataRoot, "
", sep = "")
  cat("  output: ", step2OutputRoot, "
", sep = "")
  cat("  the main run under ", originalRootData, " / ", originalRootOutput,
      " is left untouched.
", sep = "")
} else {
  cat("
Writing IN PLACE: this overwrites the main run's Step 2 output.
")
}

t0 <- Sys.time()
completed <- character(0)
skipped <- list()

for (i in seq_len(nrow(step2Plan))) {

  settingName <- step2Plan$setting[i]

  if (is.null(config$settings[[settingName]])) {
    stop(
      "Unknown setting '", settingName, "'. Known: ",
      paste(names(config$settings), collapse = ", ")
    )
  }

  useStep2Setting(settingName)

  outcomeSpec <- settingOutcome(settingName, config)
  analysisConfig$outcomeVar <- outcomeSpec$var
  config <- analysisConfig

  cat("\n############################################################\n")
  cat("STEP 2 ONLY - setting ", settingName, "\n", sep = "")
  cat("############################################################\n")

  result <- try({

    if (!is.na(step2Plan$predictorSet[i]) && !is.na(step2Plan$learner[i])) {
      selectStep1Model(step2Plan$predictorSet[i], step2Plan$learner[i])
    } else {
      cat("  keeping the model 07 selected for this setting\n")
    }

    if (runContrast) {
      cat("\n##### Bridge - contrasts #####\n")
      source("code/07b.contrast.R")
    }

    if (runCalibration) {
      cat("\n##### STEP 2a - calibration for benefit #####\n")
      source("code/08.calibration.R")
    }

    if (runSurvival) {
      # Same narrowing run_analysis.R does: 09 assumes every entry
      # carries a RACING dataset, and a contrast RACING does not
      # contain has none.
      byPopulationFile <- file.path(dataFolder, "hte_best_by_population.rds")
      allContrastsFile <- file.path(dataFolder, "hte_contrasts_all.rds")
      racingContrasts <- readRDS(
        file.path(dataFolder, "hte_contrasts_racing.rds")
      )

      if (length(racingContrasts) == 0) {
        message("No contrast has a RACING dataset; survival skipped.")
      } else {
        cat("\n##### STEP 2b - survival in RACING #####\n")
        saveRDS(racingContrasts, byPopulationFile)
        survivalResult <- try(source("code/09.survival.R"), silent = FALSE)
        saveRDS(readRDS(allContrastsFile), byPopulationFile)
        if (inherits(survivalResult, "try-error")) {
          stop(conditionMessage(attr(survivalResult, "condition")))
        }
      }
    }

    if (runOptimalTherapy) {
      cat("\n##### STEP 2c - optimal-therapy validation #####\n")
      source("code/07c.optimalTherapy.R")
    }

    TRUE
  }, silent = FALSE)

  if (inherits(result, "try-error")) {
    message(
      "\nSetting ", settingName, " failed: ",
      conditionMessage(attr(result, "condition"))
    )
    skipped[[settingName]] <- conditionMessage(attr(result, "condition"))
    next
  }

  completed <- c(completed, settingName)
}

analysisConfig$outcomeVar <- config$outcomes$ldl$var

# Put the roots back, so a run_analysis.R sourced later in the same
# session writes where it expects to.
rootDataFolder <- originalRootData
rootOutputFolder <- originalRootOutput
useSetting(NULL)

cat("\n############################################################\n")
cat("Step 2 re-run complete: ",
    if (length(completed) == 0) "nothing" else paste(completed, collapse = ", "),
    "\n", sep = "")
if (length(skipped) > 0) {
  cat("Failed:\n")
  for (nm in names(skipped)) cat("  ", nm, ": ", skipped[[nm]], "\n", sep = "")
}
cat(
  "Elapsed ",
  round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " minutes.\n",
  "NOTE: step1_model_comparison.csv is unchanged -- it still shows\n",
  "which model scored best, which may not be the one just used.\n",
  sep = ""
)
cat("############################################################\n")
