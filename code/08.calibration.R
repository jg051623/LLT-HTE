# ============================================================
# 08.calibration.R
# Calibration of the predicted treatment benefit for the selected
# model, in model development, internal validation, and RACING.
#
# This is the DRUG-PAIR arm of the reference paper's validation, and
# it follows that paper's method for a two-class comparison: Dennis
# et al, Lancet 2025 "relied upon covariate adjustment rather than
# matching to control for differences between individuals receiving
# each drug class ... subdivided the initiations into deciles based on
# predicted differences ... Within each decile, we contrasted observed
# 12-month HbA1c between initiations of each drug class, using
# adjusted linear regression models including all predictive and
# prognostic features as covariates."
#
# So, per dataset:
#
#   groups    quintiles everywhere. The paper uses deciles in CPRD
#             and quintiles in the trials; this extract is far
#             smaller than CPRD, and deciles here left groups with
#             fewer rows than adjustment terms. See the note on
#             calibrationGroupsRwd in 01.config.R.
#
#   observed  the treatment coefficient of a within-group linear
#             model. Covariate-adjusted in the RWD, where treatment
#             is not randomized; unadjusted in RACING, where it is
#             and where adjustment would only cost precision.
#
# The MATCHED arm of the paper's validation -- model-concordant vs
# model-discordant over all four arms, with an unadjusted mean paired
# difference -- is 07c.optimalTherapy.R, not this file.
#
# This is reported for the selected model, then repeated for EVERY
# learner x predictor set that 07 fitted, so the learner ranking in 07
# can be read next to the shape of each learner's miscalibration.
# Switch with calibrationAllModels in 01.config.R.
#
# 261207 removed the smooth calibration curve that used to sit beside
# the grouped one. It smoothed an AIPW pseudo-outcome against
# predicted tau, which required a second, independently cross-fitted
# set of nuisance models and was the only inverse probability weight
# in the project; it is not how the reference paper estimates an
# observed benefit. See the note at the top of 06.metrics.R.
#
# Changes relative to 261016/R/4.Calibration.R
#  - the RWD panels are covariate-adjusted instead of comparing raw
#    group means in a non-randomized cohort
#  - axis limits are derived from the data instead of being fixed at
#    [-20, 20], which silently deleted points outside that range
#  - the diagonal, slope, intercept and ICI are reported on the plot
# ============================================================

config <- analysisConfig

# The primary model, plus the best model of every RWD population that
# 07 fitted, so the pre-matching R-/DR-learner analysis is reported
# alongside the matched one.
bestByPopulationFile <- file.path(dataFolder, "hte_best_by_population.rds")

bestModels <- if (file.exists(bestByPopulationFile)) {
  readRDS(bestByPopulationFile)
} else {
  list(readRDS(file.path(dataFolder, "hte_best.rds")))
}

primaryPopulation <- readRDS(
  file.path(dataFolder, "hte_best.rds")
)$population
if (is.null(primaryPopulation)) primaryPopulation <- names(bestModels)[1]

# Primary first, so its figures are the ones printed to the console
# before any sensitivity population.
populationOrder <- c(
  intersect(primaryPopulation, names(bestModels)),
  setdiff(names(bestModels), primaryPopulation)
)

datasetLabels <- c(
  train = "(A) Model development (RWD)",
  internalTest = "(B) Internal validation (RWD)",
  racing = "(C) External validation (RACING)"
)

# ------------------------------------------------------------
# Plot helpers
# ------------------------------------------------------------
calibrationPlot <- function(result, title = "", subtitle = NULL) {

  tbl <- result$table
  tbl <- tbl[!is.na(tbl$observed), , drop = FALSE]

  if (nrow(tbl) == 0) {
    return(NULL)
  }

  lim <- range(
    c(tbl$predicted, tbl$lower, tbl$upper, 0),
    na.rm = TRUE
  )
  pad <- 0.1 * diff(lim)
  lim <- c(lim[1] - pad, lim[2] + pad)

  annotation <- sprintf(
    "slope %.2f   intercept %.2f   ICI %.2f",
    result$summary$calSlope,
    result$summary$calIntercept,
    result$summary$ici
  )

  ggplot2::ggplot(tbl, ggplot2::aes(x = predicted, y = observed)) +
    ggplot2::geom_abline(
      intercept = 0, slope = 1,
      linetype = "dashed", linewidth = 0.8, colour = "grey60"
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper),
      width = 0.02 * diff(lim), colour = "#2A6EBB"
    ) +
    ggplot2::geom_point(size = 2.6, colour = "#2A6EBB") +
    # Weighted by group size, so the line matches the reported slope.
    ggplot2::geom_smooth(
      ggplot2::aes(weight = n),
      method = "lm", formula = y ~ x, se = FALSE,
      colour = "#2A6EBB", linewidth = 0.5, linetype = "solid"
    ) +
    ggplot2::coord_cartesian(xlim = lim, ylim = lim) +
    ggplot2::labs(
      title = title,
      subtitle = if (is.null(subtitle)) annotation else
        paste0(subtitle, "\n", annotation),
      x = outcomeEffectLabel("Predicted"),
      y = outcomeEffectLabel("Observed")
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10, colour = "grey30"),
      axis.title = ggplot2::element_text(size = 12),
      axis.text = ggplot2::element_text(size = 11)
    )
}


tauDistributionPlot <- function(tauList, cutPoint) {

  plotData <- dplyr::bind_rows(lapply(names(tauList), function(nm) {
    data.frame(dataset = nm, tau = tauList[[nm]])
  }))

  plotData$dataset <- factor(
    plotData$dataset,
    levels = c("train", "internalTest", "racing"),
    labels = c("Model development", "Internal validation", "RACING")
  )

  ggplot2::ggplot(
    plotData, ggplot2::aes(x = tau, fill = dataset, colour = dataset)
  ) +
    ggplot2::geom_density(alpha = 0.25, linewidth = 0.8) +
    ggplot2::geom_vline(
      xintercept = cutPoint, linetype = "dashed", colour = "grey40"
    ) +
    ggplot2::scale_fill_manual(
      values = c("#374E55", "#79AF97", "#B24745"), name = NULL
    ) +
    ggplot2::scale_colour_manual(
      values = c("#374E55", "#79AF97", "#B24745"), name = NULL
    ) +
    ggplot2::labs(
      title = paste0(
        "Distribution of predicted ", currentOutcomeSpec(config)$shortLabel,
        " treatment effect"
      ),
      subtitle = paste0(
        "Negative = combination therapy lowers LDL more. Dashed line = ",
        format(round(cutPoint, 4)), " ", currentOutcomeSpec(config)$unit,
        ", the sign change -- NOT the HPB / LPB split, which ",
        "09.survival.R takes per dataset (see benefitCutPointMode)."
      ),
      x = outcomeEffectLabel("Predicted"),
      y = "Density"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
}

# ------------------------------------------------------------
# Run for each population, and within it for each dataset
# ------------------------------------------------------------
calibrationResults <- list()
calibrationTables <- list()
calibrationPlots <- list()
attainment <- list()

for (popName in populationOrder) {

bestModel <- bestModels[[popName]]
isPrimary <- identical(popName, primaryPopulation)

# EVERY output file is suffixed with the contrast, the primary one
# included.
#
# `popName` is the contrast -- 07b.contrast.R keys its output by
# pairTag(), so these are "modEze_vs_highMono" and friends in the
# field 08 inherited from 261106 as "population".
#
# Through 261207 the primary contrast got no suffix, on the reasoning
# that it is the headline and should have the plain name. The effect
# was the opposite: calibration_benefit_internalTest.pdf sat in a
# folder beside five files that DID name their pair, so the one file
# that looked like an overall result was in fact one specific drug
# pair, and the only way to know which was to read the config.
#
# isPrimary still decides what gets printed to the console and how
# the figure is labelled. It no longer decides the file name.
suffix <- paste0("_", popName)

cat("\n============================================================\n")
cat("Calibration - population: ", popName,
    if (isPrimary) "  (primary)" else "  (sensitivity)", "\n", sep = "")
cat("  predictor set: ", bestModel$predictorSetName, "\n", sep = "")
cat("  learner      : ", bestModel$learnerName, "\n", sep = "")
cat("============================================================\n")

for (dsName in names(bestModel$data)) {

  data <- bestModel$data[[dsName]]
  tau <- bestModel$tau[[dsName]]

  if (is.null(tau)) next

  isRct <- identical(dsName, "racing")
  adjust <- if (isRct) {
    isTRUE(config$calibrationAdjustRct)
  } else {
    isTRUE(config$calibrationAdjustRwd)
  }

  result <- calibrationForBenefit(
    data = data,
    tau = tau,
    outcomeVar = config$outcomeVar,
    treatmentVar = config$treatmentVar,
    groups = calibrationGroupsFor(dsName, config),
    adjust = adjust,
    adjustNumeric = bestModel$predictorSet$numeric,
    adjustCategory = bestModel$predictorSet$category
  )

  resultKey <- paste(popName, dsName, sep = "|")
  calibrationResults[[resultKey]] <- result

  tbl <- result$table
  tbl$population <- popName
  tbl$dataset <- dsName
  tbl$predictorSet <- bestModel$predictorSetName
  tbl$learner <- bestModel$learnerName
  tbl$adjusted <- adjust
  tbl$groupsRequested <- result$summary$groupsRequested
  tbl$groupsUsed <- result$summary$groupsUsed
  tbl$calSlope <- result$summary$calSlope
  tbl$calIntercept <- result$summary$calIntercept
  tbl$ici <- result$summary$ici
  calibrationTables[[resultKey]] <- tbl

  # The pair, spelled out on the figure as well as in the file name,
  # so a PDF opened on its own says what it is.
  contrastLabel <- if (!is.null(bestModel$contrast)) {
    paste0(
      bestModel$contrast[["treated"]], " vs ",
      bestModel$contrast[["control"]]
    )
  } else {
    popName
  }

  p <- calibrationPlot(
    result,
    title = paste0(
      datasetLabels[[dsName]],
      if (isPrimary) "" else paste0(" - ", popName, " population")
    ),
    subtitle = paste0(
      "drug pair: ", contrastLabel,
      if (isPrimary) "  (primary contrast)" else "  (secondary contrast)",
      "\n",
      if (adjust) "covariate-adjusted within group" else
        "unadjusted (randomized)",
      "  |  ", result$summary$groupsUsed, " of ",
      result$summary$groupsRequested, " groups usable",
      "  |  ", bestModel$learnerName, ", ", bestModel$predictorSetName
    )
  )

  if (!is.null(p)) {
    calibrationPlots[[resultKey]] <- p
    savePlot(p, paste0("calibration_benefit_", dsName, suffix))
    if (isPrimary) print(p)
  }
}

pTau <- tauDistributionPlot(
  bestModel$tau[!vapply(bestModel$tau, is.null, logical(1))],
  currentBenefitCutPoint(config)
)
savePlot(pTau, paste0("predicted_benefit_distribution", suffix))
if (isPrimary) print(pTau)

# ------------------------------------------------------------
# LDL target attainment by predicted benefit and treatment
# (replaces 261016/R/target_attainment.R, which referenced
#  racing_analysis before it was created and used it as the
#  denominator for the internal-validation percentages)
# ------------------------------------------------------------
targetAttainment <- function(data, tau, outcomeVar, treatmentVar,
                             cutPoint, targets, datasetName) {

  work <- data
  work$.tau <- tau
  work$.y <- as.numeric(work[[outcomeVar]])
  work$.w <- as.numeric(as.character(work[[treatmentVar]]))

  work <- work[!is.na(work$.tau) & !is.na(work$.y), , drop = FALSE]

  work$predictedBenefit <- factor(
    dplyr::if_else(work$.tau <= cutPoint, 1L, 0L),
    levels = c(0, 1),
    labels = c("No predicted benefit", "Predicted benefit")
  )

  # Treatment concordant with the prediction.
  work$concordant <- factor(
    dplyr::case_when(
      work$.tau <= cutPoint & work$.w == 1 ~ 1L,
      work$.tau <= cutPoint & work$.w == 0 ~ 0L,
      work$.tau > cutPoint & work$.w == 0 ~ 1L,
      work$.tau > cutPoint & work$.w == 1 ~ 0L
    ),
    levels = c(0, 1),
    labels = c("Discordant", "Concordant")
  )

  for (t in targets) {
    work[[paste0("ldlUnder", t)]] <- as.integer(work$.y < t)
  }

  targetCols <- paste0("ldlUnder", targets)

  byConcordance <- work %>%
    dplyr::group_by(concordant) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(targetCols),
        list(n = ~ sum(.x), pct = ~ 100 * mean(.x)),
        .names = "{.col}_{.fn}"
      ),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dataset = datasetName,
      stratum = "concordance",
      percentOfCohort = 100 * n / nrow(work)
    )

  byBenefitArm <- work %>%
    dplyr::group_by(predictedBenefit, W = .w) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(targetCols),
        list(n = ~ sum(.x), pct = ~ 100 * mean(.x)),
        .names = "{.col}_{.fn}"
      ),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dataset = datasetName,
      stratum = "benefit x arm",
      percentOfCohort = 100 * n / nrow(work)
    )

  # HPB vs LPB on its own, not crossed with the arm. The crossed
  # table above answers "within HPB, did the combination reach target
  # more often"; this one answers "did the HPB group reach target
  # more often than the LPB group", which is a different question and
  # the one that pairs with the survival split in 09.
  byBenefitGroup <- work %>%
    dplyr::group_by(predictedBenefit) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(targetCols),
        list(n = ~ sum(.x), pct = ~ 100 * mean(.x)),
        .names = "{.col}_{.fn}"
      ),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dataset = datasetName,
      stratum = "benefit group",
      percentOfCohort = 100 * n / nrow(work)
    )

  # Difference in attainment between two groups, with a test. Used
  # twice: concordant vs discordant, and HPB vs LPB. Both are
  # two-proportion comparisons on the same targets, so they share one
  # function rather than two near-copies.
  compareGroups <- function(flag, label1, label0, stratumLabel) {
    dplyr::bind_rows(lapply(targetCols, function(col) {

      x <- c(sum(work[[col]][flag == label1]),
             sum(work[[col]][flag == label0]))
      nn <- c(sum(flag == label1), sum(flag == label0))

      base <- data.frame(
        dataset = datasetName,
        stratum = stratumLabel,
        group1 = label1,
        group0 = label0,
        target = col,
        n1 = nn[1],
        n0 = nn[2],
        pct1 = NA_real_, pct0 = NA_real_,
        difference = NA_real_, lower = NA_real_, upper = NA_real_,
        pValue = NA_real_,
        stringsAsFactors = FALSE
      )

      if (any(nn == 0)) return(base)

      fit <- stats::prop.test(x = x, n = nn, correct = FALSE)

      base$pct1 <- 100 * x[1] / nn[1]
      base$pct0 <- 100 * x[2] / nn[2]
      base$difference <- 100 * (x[1] / nn[1] - x[2] / nn[2])
      base$lower <- 100 * fit$conf.int[1]
      base$upper <- 100 * fit$conf.int[2]
      base$pValue <- fit$p.value
      base
    }))
  }

  tests <- dplyr::bind_rows(
    compareGroups(
      work$concordant, "Concordant", "Discordant", "concordance"
    ),
    compareGroups(
      work$predictedBenefit,
      "Predicted benefit", "No predicted benefit", "benefit group"
    )
  )

  # Kept for the callers that still read the old column names.
  tests$concordantPct <- tests$pct1
  tests$discordantPct <- tests$pct0

  list(
    byConcordance = byConcordance,
    byBenefitArm = byBenefitArm,
    byBenefitGroup = byBenefitGroup,
    tests = dplyr::bind_rows(tests),
    data = work
  )
}

# LDL target attainment counts patients reaching 55 and 70 mg/dL, so
# it is always read off ldlAt1Year -- NOT off the setting's outcome.
#
# Through 261207 it used config$outcomeVar and was therefore skipped
# whenever that was a log ratio, which is two thirds of the settings.
# That was the wrong fix for a real problem: "log ratio below 55" is
# meaningless, but the mg/dL column is still sitting in the data,
# because 02 and 03 keep ldlAt1Year whatever the setting models. The
# question "did this patient reach 70" has the same answer in every
# setting; only the MODEL that sorted them into HPB and LPB differs.
attainmentOutcome <- config$outcomes$ldl$var

for (dsName in names(bestModel$data)) {
  tau <- bestModel$tau[[dsName]]
  if (is.null(tau)) next

  if (!attainmentOutcome %in% names(bestModel$data[[dsName]])) {
    message(
      "LDL target attainment skipped for ", dsName,
      ": no ", attainmentOutcome, " column."
    )
    next
  }

  # "Concordant" here has to mean what it means in 09, so the split
  # is resolved the same way -- per dataset, which under the default
  # quantile mode is that dataset's own median predicted benefit.
  # Using the fixed fallback instead would define concordance one way
  # in this table and another way in survival_main.csv.
  attainmentCut <- resolveBenefitCutPoint(tau, config)

  a <- targetAttainment(
    data = bestModel$data[[dsName]],
    tau = tau,
    outcomeVar = attainmentOutcome,
    treatmentVar = config$treatmentVar,
    cutPoint = attainmentCut$value,
    targets = config$ldlTargets,
    datasetName = dsName
  )

  a$byConcordance$population <- popName
  a$byBenefitArm$population <- popName
  a$byBenefitGroup$population <- popName
  a$tests$population <- popName

  # The split these percentages were cut at, so the CSV stands alone.
  for (part in c("byConcordance", "byBenefitArm", "byBenefitGroup", "tests")) {
    a[[part]]$cutPointSource <- attainmentCut$source
    a[[part]]$cutPointQuantile <- attainmentCut$quantile
    a[[part]]$cutPointValue <- attainmentCut$value
    a[[part]]$attainmentOutcome <- attainmentOutcome
    a[[part]]$setting <- currentSetting
  }

  attainment[[paste(popName, dsName, sep = "|")]] <- a
}

}   # end of the population loop

# ------------------------------------------------------------
# Combined output across populations
# ------------------------------------------------------------
calibrationTable <- dplyr::bind_rows(calibrationTables)
saveTable(calibrationTable, "calibration_for_benefit")

cat("\n=== Calibration for benefit ===\n")
cat("population = the drug-pair contrast (07b keys its output by pairTag).\n")
print(as.data.frame(calibrationTable), digits = 3)

cat("\n=== Calibration summary by contrast and dataset ===\n")
print(
  calibrationTable %>%
    dplyr::distinct(
      population, dataset, predictorSet, learner,
      groupsRequested, groupsUsed, calSlope, calIntercept, ici
    ) %>%
    as.data.frame(),
  digits = 3, row.names = FALSE
)

# Why any group produced no observed effect. The group rows are in
# calibration_for_benefit.csv with a `reason` column; this is the
# summary of it, because "the plot has fewer points than groups" is
# otherwise a dead end.
unusable <- calibrationTable %>%
  dplyr::filter(is.na(observed))

if (nrow(unusable) > 0) {
  cat("\n=== Groups with no observed effect, and why ===\n")
  cat("These are the missing points on the calibration plots.\n")
  print(
    unusable %>%
      dplyr::select(
        population, dataset, group, n, nControl, nTreated,
        nAdjustTerms, reason
      ) %>%
      as.data.frame(),
    row.names = FALSE
  )
  cat(
    "\nToo few per arm -> use fewer, wider groups",
    " (calibrationGroupsRwd / calibrationGroupsRct in 01.config.R).\n",
    "Rank deficient   -> the group has fewer rows than adjustment",
    " terms; adjust on a smaller predictor set or widen the groups.\n",
    sep = ""
  )
} else {
  cat("\nEvery group produced an observed effect.\n")
}

# A contrast x dataset that never appears above was dropped earlier,
# in 07b.contrast.R, for having fewer than 20 patients in an arm --
# or, for a contrast RACING does not contain, for having none. Name
# them, so an absent row is not mistaken for a failure here.
expectedKeys <- unlist(lapply(names(bestModels), function(p) {
  paste(p, names(bestModels[[p]]$data), sep = "|")
}))
presentKeys <- paste(calibrationTable$population, calibrationTable$dataset,
                     sep = "|")
missingKeys <- setdiff(expectedKeys, unique(presentKeys))

if (length(missingKeys) > 0) {
  cat("\n=== Contrast x dataset with no calibration at all ===\n")
  print(data.frame(
    contrast = sub("\\|.*$", "", missingKeys),
    dataset = sub("^.*\\|", "", missingKeys),
    row.names = NULL
  ), row.names = FALSE)
  cat("See contrast_summary.csv -- 07b skips a dataset with fewer",
      " than 20 patients in either arm.\n", sep = "")
}

attainmentPart <- function(part) {
  dplyr::bind_rows(lapply(attainment, function(a) a[[part]]))
}

saveTable(attainmentPart("byConcordance"), "ldl_target_by_concordance")
saveTable(attainmentPart("byBenefitArm"), "ldl_target_by_benefit_and_arm")
saveTable(attainmentPart("byBenefitGroup"), "ldl_target_by_benefit_group")
saveTable(attainmentPart("tests"), "ldl_target_tests")

attainmentTests <- attainmentPart("tests")

if (nrow(attainmentTests) > 0) {

  cat("\n=== LDL target attainment ===\n")
  cat("Read off ", attainmentOutcome,
      " (mg/dL) in every setting, including the log-ratio ones --\n",
      "the model that sorted patients into the groups differs, the\n",
      "question 'did this patient reach target' does not.\n", sep = "")

  for (s in unique(attainmentTests$stratum)) {
    cat("\n-- ", s, " --\n", sep = "")
    print(
      attainmentTests %>%
        dplyr::filter(stratum == s) %>%
        dplyr::select(
          population, dataset, target, group1, n1, pct1,
          group0, n0, pct0, difference, lower, upper, pValue
        ) %>%
        as.data.frame(),
      digits = 3, row.names = FALSE
    )
  }

  cat("\nHPB / LPB attainment is NOT a treatment comparison: both\n")
  cat("groups contain both arms. It says whether the patients the\n")
  cat("model flagged reached target more often, which is a property\n")
  cat("of who they are as much as of what they received. The\n")
  cat("benefit x arm table is the one that holds the group fixed.\n")
}

# ============================================================
# Calibration for benefit of EVERY model 07 fitted
#
# The sections above report the selected model. The comparison in 07
# ranks the learners on one number (rmseDecomposed / ICI), which says
# nothing about the shape of the miscalibration, so the same
# calibration-for-benefit is run here for every
# learner x predictor set x population x dataset combination.
#
# Nothing is refitted and nothing is recomputed: 07 already stores
# the calibration of every model x dataset, so the figures here carry
# exactly the slope and ICI that model_comparison.csv reports.
#
# Output
#   output/table/calibration_all_models.csv         slope/intercept/ICI
#   output/table/calibration_all_models_groups.csv  the group rows
#   output/plot/calibration_grid_<set>_<pop>_<ds>.pdf  panel per learner
#   output/plot/calibration/<...>.pdf               one file per model
# ============================================================

allModelsTable <- NULL
allModelsGroups <- NULL

if (isTRUE(config$calibrationAllModels)) {

  resultsFile <- file.path(dataFolder, "hte_results.rds")

  if (!file.exists(resultsFile)) {

    message(
      "calibrationAllModels is TRUE but ", resultsFile,
      " is missing; only the selected model was calibrated."
    )

  } else {

    hteResults <- readRDS(resultsFile)

    individualFolder <- file.path(plotFolder, "calibration")
    if (isTRUE(config$calibrationAllModelsIndividualPlots)) {
      dir.create(individualFolder, recursive = TRUE, showWarnings = FALSE)
    }

    # Keys are "<set>|<population>|<learner>|<dataset>", plus one
    # "...|fit" entry per model that holds the fit and no tau.
    modelKeys <- grep(
      "\\|fit$", names(hteResults$results), value = TRUE, invert = TRUE
    )

    cat("\n============================================================\n")
    cat("Calibration for benefit: all ", length(modelKeys),
        " model x dataset combinations\n", sep = "")
    cat("============================================================\n")

    groupRows <- list()
    summaryRows <- list()

    for (key in modelKeys) {

      entry <- hteResults$results[[key]]
      ctx <- hteResults$setContext[[
        paste(entry$predictorSet, entry$population, sep = "|")
      ]]

      if (is.null(ctx)) next

      data <- ctx$data[[entry$dataset]]
      tau <- entry$tau

      # tau comes from 07's stored arm predictions on exactly the rows
      # of ctx$data, so these must line up; if they do not, something
      # upstream subset one and not the other and the pairing would be
      # silently wrong.
      if (is.null(data) || is.null(tau) || length(tau) != nrow(data)) {
        message("  skipped (tau and data do not line up): ", key)
        next
      }

      isRct <- identical(entry$dataset, "racing")
      adjust <- if (isRct) {
        isTRUE(config$calibrationAdjustRct)
      } else {
        isTRUE(config$calibrationAdjustRwd)
      }

      # Computed here, for every learner, and nowhere else.
      #
      # An earlier version read entry$calibration first, with a
      # comment claiming 07 had already computed this and reported its
      # slope and ICI in model_comparison.csv. Neither half was true:
      # 07b.contrast.R writes calibration = NULL on every entry, so
      # the branch never fired, and model_comparison.csv carries
      # calSlopeOwn / calInterceptOwn, which are the calibration of
      # the FACTUAL prediction against the observed outcome -- a
      # different quantity from the calibration of predicted BENEFIT
      # that happens to share the word "slope".
      result <- try(
        calibrationForBenefit(
          data = data,
          tau = tau,
          outcomeVar = config$outcomeVar,
          treatmentVar = config$treatmentVar,
          groups = calibrationGroupsFor(entry$dataset, config),
          adjust = adjust,
          adjustNumeric = ctx$predictorSet$numeric,
          adjustCategory = ctx$predictorSet$category
        ),
        silent = TRUE
      )

      if (inherits(result, "try-error")) {
        message("  calibration failed: ", key, " - ",
                conditionMessage(attr(result, "condition")))
        next
      }

      tbl <- result$table
      tbl$predictorSet <- entry$predictorSet
      tbl$population <- entry$population
      tbl$learner <- entry$learner
      tbl$dataset <- entry$dataset
      tbl$adjusted <- adjust
      groupRows[[key]] <- tbl

      summaryRows[[key]] <- data.frame(
        predictorSet = entry$predictorSet,
        population = entry$population,
        learner = entry$learner,
        dataset = entry$dataset,
        adjusted = adjust,
        n = sum(tbl$n),
        groupsUsed = result$summary$groupsUsed,
        calSlope = result$summary$calSlope,
        calIntercept = result$summary$calIntercept,
        ici = result$summary$ici,
        tauMin = min(tbl$predicted, na.rm = TRUE),
        tauMax = max(tbl$predicted, na.rm = TRUE),
        stringsAsFactors = FALSE
      )

      if (isTRUE(config$calibrationAllModelsIndividualPlots)) {
        p <- calibrationPlot(
          result,
          title = paste0(entry$learner, " - ", entry$dataset),
          subtitle = paste0(
            entry$predictorSet, " | ", entry$population, " population | ",
            if (adjust) "covariate-adjusted within group" else "unadjusted"
          )
        )
        if (!is.null(p)) {
          savePlot(
            p,
            file.path("calibration", paste(
              "calibration", entry$predictorSet, entry$population,
              entry$learner, entry$dataset, sep = "_"
            )),
            width = 6, height = 5.5
          )
        }
      }

    }

    allModelsGroups <- dplyr::bind_rows(groupRows)
    allModelsTable <- dplyr::bind_rows(summaryRows)

    if (!is.null(allModelsTable) && nrow(allModelsTable) > 0) {

      allModelsTable <- allModelsTable %>%
        dplyr::arrange(predictorSet, population, dataset, ici)

      saveTable(allModelsTable, "calibration_all_models")
      saveTable(allModelsGroups, "calibration_all_models_groups")

      # --------------------------------------------------------
      # One panel per learner, so the shape of the miscalibration
      # can be compared at a glance within a predictor set,
      # population and dataset. Axes are shared across the panels
      # of a grid; a learner whose tau barely moves then shows up
      # as a vertical cluster rather than looking well spread.
      # --------------------------------------------------------
      calibrationGridPlot <- function(tbl, title, subtitle) {

        tbl <- tbl[!is.na(tbl$observed), , drop = FALSE]
        if (nrow(tbl) == 0) return(NULL)

        lim <- range(
          c(tbl$predicted, tbl$lower, tbl$upper, 0), na.rm = TRUE
        )
        pad <- 0.08 * diff(lim)
        lim <- c(lim[1] - pad, lim[2] + pad)

        labels <- tbl %>%
          dplyr::group_by(learner) %>%
          dplyr::summarise(
            label = sprintf(
              "slope %.2f  ICI %.2f",
              dplyr::first(calSlope), dplyr::first(ici)
            ),
            .groups = "drop"
          )
        labels$predicted <- lim[1]
        labels$observed <- lim[2]

        ggplot2::ggplot(tbl, ggplot2::aes(x = predicted, y = observed)) +
          ggplot2::geom_abline(
            intercept = 0, slope = 1,
            linetype = "dashed", linewidth = 0.6, colour = "grey60"
          ) +
          ggplot2::geom_errorbar(
            ggplot2::aes(ymin = lower, ymax = upper),
            width = 0.02 * diff(lim), colour = "#2A6EBB", linewidth = 0.4
          ) +
          ggplot2::geom_point(size = 1.8, colour = "#2A6EBB") +
          ggplot2::geom_smooth(
            ggplot2::aes(weight = n),
            method = "lm", formula = y ~ x, se = FALSE,
            colour = "#2A6EBB", linewidth = 0.4
          ) +
          ggplot2::geom_text(
            data = labels,
            ggplot2::aes(label = label),
            hjust = 0, vjust = 1, size = 2.9, colour = "grey25"
          ) +
          ggplot2::facet_wrap(~ learner) +
          ggplot2::coord_cartesian(xlim = lim, ylim = lim) +
          ggplot2::labs(
            title = title,
            subtitle = subtitle,
            x = outcomeEffectLabel("Predicted"),
            y = outcomeEffectLabel("Observed")
          ) +
          ggplot2::theme_bw() +
          ggplot2::theme(
            plot.title = ggplot2::element_text(size = 13, face = "bold"),
            plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
            strip.text = ggplot2::element_text(size = 9)
          )
      }

      gridKeys <- allModelsGroups %>%
        dplyr::distinct(predictorSet, population, dataset)

      for (i in seq_len(nrow(gridKeys))) {

        k <- gridKeys[i, ]

        tbl <- allModelsGroups %>%
          dplyr::filter(
            predictorSet == k$predictorSet,
            population == k$population,
            dataset == k$dataset
          ) %>%
          dplyr::left_join(
            allModelsTable %>%
              dplyr::select(
                predictorSet, population, learner, dataset,
                calSlope, calIntercept, ici
              ),
            by = c("predictorSet", "population", "learner", "dataset")
          )

        nLearners <- dplyr::n_distinct(tbl$learner)
        nCol <- ceiling(sqrt(nLearners))
        nRow <- ceiling(nLearners / nCol)

        pGrid <- calibrationGridPlot(
          tbl,
          title = paste0(
            if (!is.na(datasetLabels[k$dataset])) {
              datasetLabels[[k$dataset]]
            } else {
              k$dataset
            },
            " - every learner"
          ),
          subtitle = paste0(
            k$predictorSet, " | ", k$population, " population | ",
            nLearners, " learners | dashed line = perfect calibration"
          )
        )

        if (!is.null(pGrid)) {
          savePlot(
            pGrid,
            paste("calibration_grid", k$predictorSet, k$population,
                  k$dataset, sep = "_"),
            width = min(3 + 2.6 * nCol, 16),
            height = min(2.5 + 2.4 * nRow, 16)
          )
        }
      }

      cat("\n=== Calibration for benefit, every model (best ICI first) ===\n")
      for (ds in intersect(
        c("internalTest", "racing", "train"), unique(allModelsTable$dataset)
      )) {
        cat("\n-- ", ds, " --\n", sep = "")
        print(
          allModelsTable %>%
            dplyr::filter(dataset == ds) %>%
            dplyr::select(
              predictorSet, population, learner, n, groupsUsed,
              calSlope, calIntercept, ici
            ) %>%
            as.data.frame(),
          digits = 3, row.names = FALSE
        )
      }

      # The model 07 picked is not necessarily the best-calibrated
      # one; it was chosen on config$selectionMetric. Say where it
      # lands on ICI so the two criteria are not confused.
      selectionDs <- config$selectionDataset

      ranked <- allModelsTable %>%
        dplyr::filter(
          dataset == selectionDs,
          population == primaryPopulation,
          !is.na(ici)
        ) %>%
        dplyr::arrange(ici)

      if (nrow(ranked) > 0) {
        selected <- bestModels[[primaryPopulation]]
        pos <- which(
          ranked$learner == selected$learnerName &
            ranked$predictorSet == selected$predictorSetName
        )
        cat("\nSelected model (", selected$predictorSetName, " / ",
            selected$learnerName, ") ranks ",
            if (length(pos) > 0) paste0(pos[1], " of ", nrow(ranked)) else "n/a",
            " on calibration ICI in ", selectionDs, ".\n", sep = "")
        cat("Best-calibrated on ", selectionDs, ": ",
            ranked$predictorSet[1], " / ", ranked$learner[1],
            sprintf(" (ICI %.2f, slope %.2f)", ranked$ici[1], ranked$calSlope[1]),
            "\n", sep = "")
      }
    }
  }
}

saveRDS(
  list(
    calibration = calibrationResults,
    calibrationTable = calibrationTable,
    allModels = allModelsTable,
    allModelsGroups = allModelsGroups,
    attainment = attainment,
    plots = calibrationPlots
  ),
  file.path(dataFolder, "hte_calibration.rds")
)

message("Calibration done.")
