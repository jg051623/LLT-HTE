# ============================================================
# 07.model_comparison.R
#
# STEP 1 for the current setting.
#
# Fit every active learner on every active predictor set, score each
# on how well it predicts 1-year LDL, and keep the best one.
#
# The candidates are S- and T-learners over four arms. Both produce a
# predicted 1-year LDL for every patient under every arm; what is
# scored is the FACTUAL prediction, the one for the arm the patient
# actually received, because that is the only prediction with an
# observed counterpart.
#
# Output, into the current setting's folders:
#   table/step1_model_comparison.csv       every learner x set x dataset
#   table/step1_best_model.csv             the winner on all datasets
#   table/step1_optimal_therapy_<ds>.csv   which arm is optimal for whom
#   plot/step1_predicted_vs_observed_*.pdf factual prediction check
#   Data/<setting>/hte_step1_results.rds   fits, arm predictions, metrics
#   Data/<setting>/hte_step1_best.rds      the selected model
#   model/fit_<set>_<learner>.rds          EVERY fitted model, one
#                                          file each, reloadable on
#                                          its own
#   model/best_model.rds                   the winner, fixed name
#   model/model_index.csv                  what is in model/
#
# Nothing here estimates a treatment effect. Step 1 is a prediction
# problem; the contrasts are formed in 07b.contrast.R.
# ============================================================

config <- analysisConfig

if (is.null(currentSetting)) {
  stop("No setting is active. Call useSetting(\"ascvd_ldl\") first.")
}

settingSpec <- config$settings[[currentSetting]]

info <- readRDS(file.path(dataFolder, "rwd_preprocess_info.rds"))
train <- readRDS(file.path(dataFolder, "rwd_train.rds"))
internalTest <- readRDS(file.path(dataFolder, "rwd_internal.rds"))
racing <- readRDS(file.path(dataFolder, "racing.rds"))

armOrder <- info$arms
treatmentVar <- config$treatmentVar
outcomeVar <- config$outcomeVar

outcomeSpec <- settingOutcome(currentSetting, config)

if (!identical(outcomeVar, outcomeSpec$var)) {
  stop(
    "config$outcomeVar is '", outcomeVar, "' but setting ", currentSetting,
    " declares '", outcomeSpec$var,
    "'. run_analysis.R sets it per setting; do not source 07 on its own ",
    "without setting it."
  )
}

cat("\n============================================================\n")
cat("STEP 1 - setting ", currentSetting, ": ", settingSpec$label, "\n", sep = "")
cat("  outcome  : ", outcomeVar, "  (", outcomeSpec$label, ")\n", sep = "")
cat("  arms     : ", paste(armOrder, collapse = ", "),
    "  (reference: ", info$armReference, ")\n", sep = "")
cat("  train    : ", nrow(train), " episodes\n", sep = "")
cat("  internal : ", nrow(internalTest), " episodes\n", sep = "")
cat("  RACING   : ", nrow(racing), " participants\n", sep = "")
cat("============================================================\n")

asArmFactor <- function(data) {
  data[[treatmentVar]] <- factor(
    as.character(data[[treatmentVar]]), levels = armOrder
  )
  data
}

train <- asArmFactor(train)
internalTest <- asArmFactor(internalTest)
racing <- asArmFactor(racing)

# ------------------------------------------------------------
# Restrict a dataset to the rows one predictor set can use
#
# This should now drop nothing except outcome-missing rows, and it is
# kept as the check that says so:
#
#   train / internalTest  02 imputes every numeric candidate and
#                         drops rows with a missing categorical, over
#                         the UNION of this population's predictor
#                         sets, and stops if any NA survives.
#   racing                03 section 8b applies one complete-case
#                         filter over that same union.
#
# outcomeVar stays in `vars` on purpose: a lnRatio setting has no
# outcome for a patient with no observed baseline LDL. That drop is
# driven by the outcome, so it removes the same rows from every
# predictor set, and the comparison below stays a comparison of
# models on one population rather than of models each on the
# population its own appetite for covariates left it.
# ------------------------------------------------------------
completeForSet <- function(data, predictorSet, label) {
  vars <- c(predictorSet$numeric, predictorSet$category, outcomeVar)
  absent <- setdiff(vars, names(data))
  if (length(absent) > 0) {
    stop(label, " is missing: ", paste(absent, collapse = ", "))
  }

  predictorVars <- c(predictorSet$numeric, predictorSet$category)
  keep <- stats::complete.cases(data[vars])

  # Separate the two reasons, because they mean different things: an
  # outcome-driven drop is shared by every predictor set, a
  # predictor-driven one is not and should no longer happen.
  nPredictorDrop <- sum(!stats::complete.cases(data[predictorVars]))

  if (sum(keep) < nrow(data)) {
    message(sprintf(
      "  %-30s %d -> %d rows (%d dropped: %d missing outcome, %d missing predictors)",
      label, nrow(data), sum(keep), nrow(data) - sum(keep),
      nrow(data) - sum(keep) - nPredictorDrop, nPredictorDrop
    ))
  }

  if (nPredictorDrop > 0) {
    warning(
      label, ": ", nPredictorDrop,
      " row(s) dropped for a MISSING PREDICTOR in predictor set '",
      paste(predictorVars, collapse = ", "),
      "'. 02 and 03 are supposed to leave the predictors complete, so ",
      "the predictor sets are no longer being scored on the same rows ",
      "and their RMSEs are not comparable. Check that this variable is ",
      "in the union 02/03 filtered on."
    )
  }

  data[keep, , drop = FALSE]
}

# ------------------------------------------------------------
# Main loop: predictor set x learner
# ------------------------------------------------------------
allMetrics <- list()
allResults <- list()
setContext <- list()

# The predictor sets of THIS setting, with its exclusions applied:
# a new-user setting has no priorStatin and no priorEzetimibe,
# because both are constant there.
settingPredictorSets <- resolvePredictorSets(currentSetting, config)
setNames_ <- names(settingPredictorSets)
if (length(setNames_) == 0) {
  stop("No predictor set survives for setting ", currentSetting, ".")
}

learnerNames <- intersect(activeLearners, names(learnerRegistry))
if (length(learnerNames) == 0) {
  stop("activeLearners does not match any entry of learnerRegistry.")
}

for (setName in setNames_) {

  predictorSet <- settingPredictorSets[[setName]]

  cat("\n--- Predictor set: ", setName, " - ", predictorSet$label, " ---\n", sep = "")
  cat("  numeric (", length(predictorSet$numeric), "): ",
      paste(predictorSet$numeric, collapse = ", "), "\n", sep = "")
  cat("  category(", length(predictorSet$category), "): ",
      paste(predictorSet$category, collapse = ", "), "\n", sep = "")

  trainSet <- completeForSet(train, predictorSet, "train")
  internalSet <- completeForSet(internalTest, predictorSet, "internalTest")
  racingSet <- completeForSet(racing, predictorSet, "racing")

  # Drop factor levels that vanished after subsetting, then apply the
  # train levels everywhere so model.matrix() builds one column set.
  for (v in predictorSet$category) {
    # 02 and 03 store the categoricals as factors. A character or
    # integer column would make levels() NULL, and
    # factor(x, levels = character(0)) turns EVERY value into NA --
    # completeForSet() below would then silently drop the whole
    # dataset. Take the levels from the values in that case.
    lev <- if (is.factor(trainSet[[v]])) {
      levels(trainSet[[v]])
    } else {
      sort(unique(as.character(trainSet[[v]])))
    }
    lev <- lev[lev %in% as.character(trainSet[[v]])]
    if (length(lev) < 2) {
      warning(
        "Predictor '", v, "' is constant in train for set '", setName,
        "'; it will contribute nothing."
      )
    }
    trainSet[[v]] <- factor(as.character(trainSet[[v]]), levels = lev)
    internalSet[[v]] <- factor(as.character(internalSet[[v]]), levels = lev)
    racingSet[[v]] <- factor(as.character(racingSet[[v]]), levels = lev)
  }

  # Re-levelling can turn a validation-only category into NA, which
  # model.matrix() would silently drop. Remove those rows explicitly
  # so the row counts stay aligned with the predictions.
  internalSet <- completeForSet(internalSet, predictorSet, "internalTest (relevel)")
  racingSet <- completeForSet(racingSet, predictorSet, "racing (relevel)")

  armsInTrain <- armOrder[
    vapply(armOrder, function(a) sum(trainSet[[treatmentVar]] == a), numeric(1)) > 0
  ]

  if (length(armsInTrain) < length(armOrder)) {
    message(
      "  Predictor set '", setName, "' leaves no training rows for arm(s) ",
      paste(setdiff(armOrder, armsInTrain), collapse = ", "),
      "; this set is skipped for this setting."
    )
    next
  }

  evalData <- list(
    train = trainSet,
    internalTest = internalSet,
    racing = racingSet
  )

  # One design spec per design flavour, always on the full arm level
  # set so every dataset is encoded identically.
  designSpecs <- list()
  for (d in unique(vapply(
    learnerRegistry[learnerNames], function(s) s$design, character(1)
  ))) {
    designSpecs[[d]] <- buildDesignSpec(
      train = trainSet,
      predictorSet = predictorSet,
      design = d,
      treatmentVar = treatmentVar,
      treatmentLevels = armOrder,
      knotProbs = config$knotProbs
    )
  }

  setContext[[setName]] <- list(
    predictorSet = predictorSet,
    predictorSetName = setName,
    designSpecs = designSpecs,
    data = evalData
  )

  for (learnerName in learnerNames) {

    spec <- learnerRegistry[[learnerName]]
    designSpec <- designSpecs[[spec$design]]

    cat(sprintf("  %-18s ", learnerName))

    fit <- try(
      fitLearner(
        spec = spec,
        train = trainSet,
        designSpec = designSpec,
        config = config
      ),
      silent = TRUE
    )

    if (inherits(fit, "try-error")) {
      cat("FAILED: ", conditionMessage(attr(fit, "condition")), "\n", sep = "")
      next
    }

    ok <- TRUE
    internalRmse <- NA_real_

    for (dsName in names(evalData)) {

      # RACING contains only two of the four arms, so the
      # optimal-therapy rule there is restricted to the arms the
      # trial actually offered.
      restrictTo <- if (identical(dsName, "racing")) config$racingArms else NULL

      ev <- try(
        armModelMetrics(
          fit = fit,
          data = evalData[[dsName]],
          config = config,
          datasetName = dsName,
          predictorSetName = setName,
          learnerName = learnerName,
          restrictTo = restrictTo
        ),
        silent = TRUE
      )

      if (inherits(ev, "try-error")) {
        cat("eval failed on ", dsName, ": ",
            conditionMessage(attr(ev, "condition")), " ", sep = "")
        ok <- FALSE
        next
      }

      allMetrics[[length(allMetrics) + 1]] <- ev$metrics

      if (identical(dsName, "internalTest")) {
        internalRmse <- ev$metrics$rmseOwn
      }

      allResults[[paste(setName, learnerName, dsName, sep = "|")]] <- list(
        predictorSet = setName,
        learner = learnerName,
        dataset = dsName,
        armOutcomes = ev$armOutcomes,
        factual = ev$factual,
        optimalArm = ev$optimalArm
      )
    }

    if (ok) {
      cat(sprintf("ok  (internal RMSE %.2f)\n", internalRmse))
    } else {
      cat("\n")
    }

    allResults[[paste(setName, learnerName, "fit", sep = "|")]] <- list(
      predictorSet = setName,
      learner = learnerName,
      fit = fit
    )
  }
}

metricsTable <- dplyr::bind_rows(allMetrics)

if (nrow(metricsTable) == 0) {
  stop("Every learner failed in setting ", currentSetting, ".")
}

metricsTable$setting <- currentSetting
metricsTable$population <- settingSpec$population
metricsTable$outcome <- settingSpec$outcome
metricsTable$outcomeVar <- outcomeVar

saveTable(metricsTable, "step1_model_comparison")

cat("\n\n=== Step 1: ", outcomeSpec$label, " prediction ===\n", sep = "")
cat("rmseOwn is the error of the predicted outcome under the arm the ",
    "patient received, in ", outcomeSpec$unit, ".\n", sep = "")
print(
  metricsTable %>%
    dplyr::filter(dataset != "train") %>%
    dplyr::select(
      predictorSet, learner, dataset, n,
      rmseOwn, maeOwn, r2Own, rmseWorstArm, propConcordant
    ) %>%
    dplyr::arrange(dataset, predictorSet, rmseOwn) %>%
    as.data.frame(),
  digits = 4, row.names = FALSE
)

perArmColumns <- grep("^rmse_", names(metricsTable), value = TRUE)
if (length(perArmColumns) > 0) {
  cat("\n=== Per-arm prediction error (internal validation) ===\n")
  print(
    metricsTable %>%
      dplyr::filter(dataset == "internalTest") %>%
      dplyr::select(
        predictorSet, learner, dplyr::all_of(perArmColumns)
      ) %>%
      as.data.frame(),
    digits = 4, row.names = FALSE
  )
}

# ------------------------------------------------------------
# Pick the model
# ------------------------------------------------------------
selectionDataset <- config$selectionDataset
selectionMetric <- config$selectionMetric

lowerIsBetter <- c("rmseOwn", "maeOwn", "mapeOwn", "rmseWorstArm")
higherIsBetter <- c("r2Own")

if (!selectionMetric %in% c(lowerIsBetter, higherIsBetter)) {
  stop(
    "Unsupported selectionMetric '", selectionMetric,
    "'. Step 1 scores the factual prediction; use one of: ",
    paste(c(lowerIsBetter, higherIsBetter), collapse = ", ")
  )
}

candidates <- metricsTable %>%
  dplyr::filter(
    dataset == selectionDataset,
    !is.na(.data[[selectionMetric]])
  )

if (nrow(candidates) == 0) {
  stop(
    "No learner produced ", selectionMetric, " on ", selectionDataset,
    " in setting ", currentSetting, "."
  )
}

candidates <- if (selectionMetric %in% lowerIsBetter) {
  candidates %>% dplyr::arrange(.data[[selectionMetric]])
} else {
  candidates %>% dplyr::arrange(dplyr::desc(.data[[selectionMetric]]))
}

best <- candidates[1, ]
automaticBest <- best

# A hand-picked model, if 01.config.R names one for this setting.
# Every learner was still fitted and scored above; only the handover
# to Step 2 changes.
override <- resolveStep1Override(currentSetting, config)
overrideUsed <- FALSE

if (!is.null(override)) {

  chosen <- candidates[
    candidates$predictorSet == override$predictorSet &
      candidates$learner == override$learner, , drop = FALSE
  ]

  if (nrow(chosen) == 0) {
    stop(
      "step1Override names ", override$predictorSet, " / ",
      override$learner, " for setting ", currentSetting,
      ", which produced no ", selectionMetric, " on ", selectionDataset,
      ". It either failed to fit or is not active.\nAvailable:\n  ",
      paste(
        paste(candidates$predictorSet, candidates$learner, sep = " / "),
        collapse = "\n  "
      )
    )
  }

  best <- chosen[1, ]
  overrideUsed <- TRUE

  message(
    "Step 1 winner OVERRIDDEN in setting ", currentSetting, ": using ",
    best$predictorSet, " / ", best$learner, " instead of the best-scoring ",
    automaticBest$predictorSet, " / ", automaticBest$learner, "."
  )
}

cat("\n============================================================\n")
cat("Step 1 winner, setting ", currentSetting, "\n", sep = "")
cat("  criterion     : ", selectionMetric, " on ", selectionDataset, "\n", sep = "")
cat("  predictor set : ", best$predictorSet, "\n", sep = "")
cat("  learner       : ", best$learner,
    " (", best$family, " / ", best$engine, " / ", best$design, ")\n", sep = "")
cat(sprintf("  value         : %.4f\n", best[[selectionMetric]]))

if (overrideUsed) {
  cat("  SELECTED BY   : analysisConfig$step1Override, NOT by the criterion\n")
  cat("  best-scoring  : ", automaticBest$predictorSet, " / ",
      automaticBest$learner,
      sprintf(" (%s %.4f)\n", selectionMetric,
              automaticBest[[selectionMetric]]), sep = "")
} else {
  cat("  SELECTED BY   : the criterion above\n")
}
cat("============================================================\n")

bestRows <- metricsTable %>%
  dplyr::filter(predictorSet == best$predictorSet, learner == best$learner)

# In the file as well as the log. A CSV read later must say whether
# this model won or was chosen.
bestRows$selectedBy <- if (overrideUsed) "step1Override" else "criterion"
bestRows$automaticBestPredictorSet <- automaticBest$predictorSet
bestRows$automaticBestLearner <- automaticBest$learner

print(as.data.frame(bestRows), digits = 4, row.names = FALSE)
saveTable(bestRows, "step1_best_model")

bestContext <- setContext[[best$predictorSet]]
bestFit <- allResults[[
  paste(best$predictorSet, best$learner, "fit", sep = "|")
]]$fit

bestArmOutcomes <- list()
bestOptimalArm <- list()

for (dsName in c("train", "internalTest", "racing")) {
  key <- paste(best$predictorSet, best$learner, dsName, sep = "|")
  if (!is.null(allResults[[key]])) {
    bestArmOutcomes[[dsName]] <- allResults[[key]]$armOutcomes
    bestOptimalArm[[dsName]] <- allResults[[key]]$optimalArm
  }
}

bestModel <- list(
  setting = currentSetting,
  settingLabel = settingSpec$label,
  population = settingSpec$population,
  outcome = settingSpec$outcome,
  outcomeVar = outcomeVar,
  outcomeSpec = outcomeSpec,
  selection = list(
    metric = selectionMetric,
    dataset = selectionDataset,
    value = best[[selectionMetric]]
  ),
  predictorSetName = best$predictorSet,
  predictorSet = settingPredictorSets[[best$predictorSet]],
  learnerName = best$learner,
  learnerSpec = learnerRegistry[[best$learner]],
  arms = armOrder,
  armReference = info$armReference,
  fit = bestFit,
  designSpec = bestFit$designSpec,
  data = bestContext$data,
  armOutcomes = bestArmOutcomes,
  optimalArm = bestOptimalArm,
  metrics = bestRows
)

saveRDS(bestModel, file.path(dataFolder, "hte_step1_best.rds"))

saveRDS(
  list(
    metrics = metricsTable,
    results = allResults,
    setContext = setContext
  ),
  file.path(dataFolder, "hte_step1_results.rds")
)

# ------------------------------------------------------------
# Every fitted model, one RDS each, in output/<setting>/model/
#
# The fits were already inside hte_step1_results.rds, but only as
# part of a single object that also carries every dataset copy and
# every arm-prediction matrix -- so loading one model meant loading
# all of them and the data besides. useSetting() has created
# output/<setting>/model/ since 261110 and nothing has ever written
# to it.
#
# What is saved is the `fit` object fitLearner() returned. That is
# enough to predict on new data on its own, because fitLearner()
# attaches designSpec to it, and predictArmOutcomes(fit, data) needs
# nothing else:
#
#   fit <- readRDS("output/ascvd_ldl/model/fit_allFeatures_t_ridge_spline.rds")
#   armOutcomes <- predictArmOutcomes(fit$fit, newData)
#
# (04.designMatrix.R, 05.learners.R and 06b.armMetrics.R have to be
# sourced first -- the fit holds the spec, not the code.)
#
# model_index.csv lists what is there with the metrics that chose
# between them, so the folder can be read without loading anything.
# ------------------------------------------------------------
dir.create(modelFolder, recursive = TRUE, showWarnings = FALSE)

#' Make an xgboost fit survive saveRDS().
#'
#' An xgb.Booster is an external pointer. saveRDS() writes it happily
#' and the reloaded object then fails on first use with "invalid
#' external pointer" unless the raw serialisation is attached first.
#' glmnet fits are ordinary R objects and need nothing.
#'
#' Two xgboost eras, because this has to work on whatever is
#' installed on the analysis server:
#'
#'   < 2.1   xgb.Booster.complete(saveraw = TRUE) fills $raw, and
#'           predict() restores the handle from it.
#'   >= 3.0  xgb.Booster.complete is REMOVED; Booster objects
#'           serialise natively, so saveRDS alone is enough.
#'
#' A raw copy is kept in both cases, so a file written under one
#' version can still be rebuilt by hand under the other with
#' xgb.load.raw().
completeBooster <- function(fit) {
  if (is.null(fit)) return(fit)

  hasComplete <- "xgb.Booster.complete" %in%
    getNamespaceExports("xgboost")

  fixOne <- function(x) {
    if (!inherits(x$booster, "xgb.Booster")) return(x)

    if (hasComplete) {
      x$booster <- xgboost::xgb.Booster.complete(x$booster, saveraw = TRUE)
    }

    x$rawModel <- try(xgboost::xgb.save.raw(x$booster), silent = TRUE)
    if (inherits(x$rawModel, "try-error")) x$rawModel <- NULL

    x
  }

  if (!is.null(fit$fit)) fit$fit <- fixOne(fit$fit)
  if (!is.null(fit$fits)) fit$fits <- lapply(fit$fits, fixOne)
  fit
}

modelRows <- list()

for (setName in names(setContext)) {
  for (learnerName in learnerNames) {

    key <- paste(setName, learnerName, "fit", sep = "|")
    entry <- allResults[[key]]

    # A learner that failed to fit has no entry. Record it as a row
    # with no file, so the index says it was attempted and lost
    # rather than silently omitting it.
    if (is.null(entry) || is.null(entry$fit)) {
      modelRows[[length(modelRows) + 1]] <- data.frame(
        setting = currentSetting,
        predictorSet = setName,
        learner = learnerName,
        family = NA_character_,
        engine = NA_character_,
        design = NA_character_,
        isStep1Winner = FALSE,
        file = NA_character_,
        rmseOwnInternal = NA_real_,
        note = "fit failed",
        stringsAsFactors = FALSE
      )
      next
    }

    fit <- completeBooster(entry$fit)
    fileName <- paste0("fit_", setName, "_", learnerName, ".rds")

    isWinner <- identical(setName, best$predictorSet) &&
      identical(learnerName, best$learner)

    internalRow <- metricsTable[
      metricsTable$predictorSet == setName &
        metricsTable$learner == learnerName &
        metricsTable$dataset == "internalTest", , drop = FALSE
    ]

    saveRDS(
      list(
        setting = currentSetting,
        settingLabel = settingSpec$label,
        population = settingSpec$population,
        outcome = settingSpec$outcome,
        outcomeVar = outcomeVar,
        outcomeSpec = outcomeSpec,
        predictorSetName = setName,
        predictorSet = settingPredictorSets[[setName]],
        learnerName = learnerName,
        learnerSpec = learnerRegistry[[learnerName]],
        arms = armOrder,
        armReference = info$armReference,
        designSpec = fit$designSpec,
        fit = fit,
        isStep1Winner = isWinner,
        metrics = metricsTable[
          metricsTable$predictorSet == setName &
            metricsTable$learner == learnerName, , drop = FALSE
        ]
      ),
      file.path(modelFolder, fileName)
    )

    modelRows[[length(modelRows) + 1]] <- data.frame(
      setting = currentSetting,
      predictorSet = setName,
      learner = learnerName,
      family = fit$family,
      engine = fit$engine,
      design = fit$design,
      isStep1Winner = isWinner,
      file = fileName,
      rmseOwnInternal = if (nrow(internalRow) > 0) {
        internalRow$rmseOwn[1]
      } else {
        NA_real_
      },
      note = "",
      stringsAsFactors = FALSE
    )
  }
}

# The winner again under a fixed name, so downstream code and a
# reader both have one obvious entry point.
saveRDS(bestModel, file.path(modelFolder, "best_model.rds"))

modelIndex <- dplyr::bind_rows(modelRows)
utils::write.csv(
  modelIndex,
  file.path(modelFolder, "model_index.csv"),
  row.names = FALSE
)

cat("\n=== Saved models (", modelFolder, ") ===\n", sep = "")
print(
  modelIndex[, c("predictorSet", "learner", "family", "engine", "design",
                 "isStep1Winner", "rmseOwnInternal", "note")],
  digits = 4, row.names = FALSE
)
message(
  "Saved ", sum(!is.na(modelIndex$file)), " of ", nrow(modelIndex),
  " fitted models to ", modelFolder,
  " (plus best_model.rds and model_index.csv)."
)

# ------------------------------------------------------------
# Predicted optimal therapy, and how well the factual prediction
# tracks the observed outcome
# ------------------------------------------------------------
for (dsName in names(bestArmOutcomes)) {

  data <- bestContext$data[[dsName]]
  armOutcomes <- bestArmOutcomes[[dsName]]
  optimal <- bestOptimalArm[[dsName]]

  subgroupTable <- optimalTherapyBySubgroup(
    data = data,
    optimal = optimal,
    predictorSet = bestModel$predictorSet,
    datasetName = dsName
  )
  subgroupTable$setting <- currentSetting
  saveTable(subgroupTable, paste0("step1_optimal_therapy_", dsName))

  if (identical(dsName, "internalTest")) {
    cat("\n=== Predicted optimal arm, internal validation ===\n")
    print(
      subgroupTable %>%
        dplyr::filter(variable == "Overall") %>%
        dplyr::select(arm, n, percent) %>%
        as.data.frame(),
      digits = 3, row.names = FALSE
    )
  }

  plotData <- data.frame(
    observed = as.numeric(data[[outcomeVar]]),
    predicted = factualPrediction(armOutcomes, as.character(data[[treatmentVar]])),
    arm = as.character(data[[treatmentVar]])
  )

  p <- ggplot2::ggplot(
    plotData, ggplot2::aes(x = predicted, y = observed)
  ) +
    ggplot2::geom_abline(
      intercept = 0, slope = 1,
      linetype = "dashed", colour = "grey60", linewidth = 0.8
    ) +
    ggplot2::geom_point(alpha = 0.25, size = 0.9, colour = "#2A6EBB") +
    # No LOESS trend line. The dashed identity line is the reference
    # that matters here -- the question is whether the factual
    # prediction sits on it -- and a smoother through a cloud this
    # dense mostly drew attention to wiggles in the sparse tails.
    ggplot2::facet_wrap(~ arm) +
    ggplot2::labs(
      title = paste0(
        "Predicted vs observed ", outcomeSpec$shortLabel, " - ", dsName,
        " (setting ", currentSetting, ")"
      ),
      subtitle = paste0(
        bestModel$learnerName, ", ", bestModel$predictorSetName,
        " | the arm each patient actually received"
      ),
      x = paste0("Predicted ", outcomeSpec$shortLabel, " (", outcomeSpec$unit, ")"),
      y = paste0("Observed ", outcomeSpec$shortLabel, " (", outcomeSpec$unit, ")")
    ) +
    ggplot2::theme_bw()

  savePlot(p, paste0("step1_predicted_vs_observed_", dsName),
           width = 9, height = 7)
}

message("Step 1 done for setting ", currentSetting, ".")
