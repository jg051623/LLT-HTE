# ============================================================
# 07b.contrast.R
#
# The bridge between Step 1 and Step 2, and the ONLY place that
# knows about both.
#
# Step 1 produced a model that predicts 1-year LDL under each of four
# arms. The HTE framework of 261106 -- 08.calibration.R and
# 09.survival.R, used here without a single edit -- speaks a
# different language: one binary exposure W in {0, 1} and one scalar
#
#     tau(x) = E[Y | W = 1, x] - E[Y | W = 0, x]
#
# per patient.
#
# This file translates. For a contrast (control arm a, treated arm b)
# it takes the rows in those two arms, sets W = 1 for b and 0 for a,
# and reads tau straight off the Step 1 predictions as
#
#     tau_i = Yhat_i(b) - Yhat_i(a)
#
# The result is written in exactly the shape 08 and 09 expect to read.
#
# 261207 cross-fits no nuisance here. The AIPW pseudo-outcome and the
# smooth calibration curve it fed are gone (see the note at the top of
# 06.metrics.R); the observed benefit of a drug-pair comparison is now
# the adjusted within-group regression of Dennis et al, which 08 fits
# from the covariate columns of the dataset this file writes.
#
# Negative tau means arm b gives the lower 1-year LDL, i.e. b is the
# better arm for that patient. The 261106 sign convention, unchanged.
#
# Contrasts produced
#   primary    analysisConfig$benefitPair   (modEze vs highMono, the
#              only contrast RACING can validate; also the 261106
#              contrast, so the two studies are comparable)
#   secondary  every other arm pair, RWD datasets plus RACING where
#              the arms exist
#
# In RACING the primary contrast and the optimal-therapy rule are the
# same thing: the trial randomized only those two arms, so the arm
# with the lower predicted LDL is whichever side of tau = 0 the
# patient falls on. That is what makes the predicted-benefit split in
# 09.survival.R a randomized comparison.
#
# Output, into the current setting's folders:
#   Data/<setting>/hte_best.rds                the primary contrast
#   Data/<setting>/hte_best_by_population.rds  every contrast, primary
#                                              first ("population" is
#                                              the contrast, which is
#                                              how 08/09 suffix their
#                                              per-contrast output)
#   Data/<setting>/hte_results.rds             every Step 1 learner on
#                                              the primary contrast,
#                                              for the all-models
#                                              calibration in 08
#   table/contrast_summary.csv
# ============================================================

config <- analysisConfig

if (is.null(currentSetting)) {
  stop("No setting is active. Call useSetting(\"ascvd_ldl\") first.")
}

step1File <- file.path(dataFolder, "hte_step1_best.rds")
if (!file.exists(step1File)) {
  stop("Not found: ", step1File, "\nRun 07.model_comparison.R first.")
}

bestStep1 <- readRDS(step1File)
step1Results <- readRDS(file.path(dataFolder, "hte_step1_results.rds"))

treatmentVar <- config$treatmentVar
outcomeVar <- config$outcomeVar

# On this setting's outcome scale -- mg/dL or log ratio. Used here
# only to report what share of each dataset falls on the benefit side
# of it; 09.survival.R is where it actually splits anything.
benefitCut <- currentBenefitCutPoint(config)

primaryPair <- config$benefitPair
primaryTag <- pairTag(primaryPair)

cat("\n============================================================\n")
cat("Step 1 -> Step 2 bridge, setting ", currentSetting, "\n", sep = "")
cat("  model          : ", bestStep1$learnerName, " / ",
    bestStep1$predictorSetName, "\n", sep = "")
cat("  primary contrast: ", primaryPair[["treated"]], " vs ",
    primaryPair[["control"]], "\n", sep = "")
cat("============================================================\n")

# ------------------------------------------------------------
# Build one contrast for one dataset
# ------------------------------------------------------------

#' Turn a four-arm prediction into the binary object 08/09 read.
#'
#' @param data        the dataset, arm in `treatmentVar`
#' @param armOutcomes n x K predicted 1-year LDL
#' @param pair        c(control = , treated = )
#' @param label       dataset name, for messages
#' @return NULL when the two arms are not both present
buildContrastDataset <- function(data, armOutcomes, pair, label = "") {

  control <- pair[["control"]]
  treated <- pair[["treated"]]

  armChar <- as.character(data[[treatmentVar]])
  keep <- which(armChar %in% c(control, treated))

  if (length(keep) == 0) return(NULL)

  sub <- data[keep, , drop = FALSE]
  subArm <- armChar[keep]

  nControl <- sum(subArm == control)
  nTreated <- sum(subArm == treated)

  # Both arms, and enough of each that 08 can fit its adjusted
  # within-group regression once the rows are split into groups of
  # predicted benefit.
  if (nControl < 20 || nTreated < 20) {
    message(sprintf(
      "    %-14s %s: only %d control / %d treated; contrast skipped.",
      label, pairTag(pair), nControl, nTreated
    ))
    return(NULL)
  }

  tau <- as.numeric(armOutcomes[keep, treated]) -
    as.numeric(armOutcomes[keep, control])

  # The arm code is kept alongside the binary coding, because W is
  # about to stop carrying it.
  #
  # 261207 builds no covariate matrix here any more. It used to, to
  # cross-fit the AIPW nuisances -- and because the design spec knows
  # the four arm codes, that call had to come BEFORE the 0/1 recoding
  # or it stopped with "the data contain arm(s) the model was not
  # built on: 0, 1". With the nuisances gone the ordering trap is gone
  # with them: 08 adjusts inside each group with a plain lm() on the
  # named covariate columns, which it reads off `sub` directly.
  sub$armCode <- subArm
  sub[[treatmentVar]] <- factor(
    dplyr::if_else(subArm == treated, "1", "0"),
    levels = c("0", "1")
  )

  list(
    data = sub,
    tau = tau,
    n = nrow(sub),
    nControl = nControl,
    nTreated = nTreated
  )
}

#' Assemble one contrast across every dataset, in hte_best.rds shape.
buildContrast <- function(pair, armOutcomesByDataset, dataByDataset,
                          step1) {

  tag <- pairTag(pair)

  cat("\n  contrast ", tag, "\n", sep = "")

  dataOut <- list()
  tauOut <- list()
  rows <- list()

  for (dsName in names(dataByDataset)) {

    armOutcomes <- armOutcomesByDataset[[dsName]]
    if (is.null(armOutcomes)) next

    built <- buildContrastDataset(
      data = dataByDataset[[dsName]],
      armOutcomes = armOutcomes,
      pair = pair,
      label = dsName
    )

    if (is.null(built)) next

    dataOut[[dsName]] <- built$data
    tauOut[[dsName]] <- built$tau

    rows[[dsName]] <- data.frame(
      setting = currentSetting,
      contrast = tag,
      control = pair[["control"]],
      treated = pair[["treated"]],
      dataset = dsName,
      n = built$n,
      nControl = built$nControl,
      nTreated = built$nTreated,
      tauMean = mean(built$tau),
      tauSd = stats::sd(built$tau),
      tauP10 = stats::quantile(built$tau, 0.10, names = FALSE),
      tauP90 = stats::quantile(built$tau, 0.90, names = FALSE),
      propPredictedBenefit = mean(built$tau <= benefitCut),
      stringsAsFactors = FALSE
    )

    cat(sprintf(
      "    %-14s n=%5d (%d vs %d)  mean tau %7.2f  %.0f%% below cut-point\n",
      dsName, built$n, built$nControl, built$nTreated,
      mean(built$tau), 100 * mean(built$tau <= benefitCut)
    ))
  }

  if (length(dataOut) == 0) return(NULL)

  list(
    object = list(
      # The fields 08 and 09 read.
      selection = list(
        metric = step1$selection$metric,
        dataset = step1$selection$dataset,
        population = tag,
        value = step1$selection$value
      ),
      predictorSetName = step1$predictorSetName,
      predictorSet = step1$predictorSet,
      population = tag,
      populationLabel = paste0(
        pair[["treated"]], " vs ", pair[["control"]],
        " (setting ", currentSetting, ")"
      ),
      learnerName = step1$learnerName,
      learnerSpec = step1$learnerSpec,
      fit = step1$fit,
      data = dataOut,
      tau = tauOut,
      metrics = step1$metrics,

      # Extras that are ours, ignored by 08/09.
      contrast = pair,
      setting = currentSetting,
      arms = step1$arms
    ),
    summary = dplyr::bind_rows(rows)
  )
}

# ------------------------------------------------------------
# Primary and secondary contrasts
# ------------------------------------------------------------
pairsToRun <- c(list(primaryPair), secondaryArmPairs(config))

byPopulation <- list()
summaryRows <- list()

for (pair in pairsToRun) {

  built <- buildContrast(
    pair = pair,
    armOutcomesByDataset = bestStep1$armOutcomes,
    dataByDataset = bestStep1$data,
    step1 = bestStep1
  )

  if (is.null(built)) {
    message("  contrast ", pairTag(pair), " produced no usable dataset.")
    next
  }

  byPopulation[[pairTag(pair)]] <- built$object
  summaryRows[[pairTag(pair)]] <- built$summary
}

if (length(byPopulation) == 0) {
  stop(
    "No contrast could be built in setting ", currentSetting,
    ". Check the arm counts above."
  )
}

if (is.null(byPopulation[[primaryTag]])) {
  stop(
    "The primary contrast ", primaryTag, " could not be built in setting ",
    currentSetting, ", so 09.survival.R would have no randomized ",
    "comparison to run. Check that both arms are present."
  )
}

contrastSummary <- dplyr::bind_rows(summaryRows)
saveTable(contrastSummary, "contrast_summary")

cat("\n=== Contrasts handed to the HTE framework ===\n")
print(as.data.frame(contrastSummary), digits = 3, row.names = FALSE)

saveRDS(byPopulation[[primaryTag]], file.path(dataFolder, "hte_best.rds"))
saveRDS(byPopulation, file.path(dataFolder, "hte_best_by_population.rds"))

# The canonical copy. hte_best_by_population.rds is narrowed to the
# RACING-capable contrasts between 08 and 09 by run_analysis.R, and
# restored from this file afterwards -- see the note there.
saveRDS(byPopulation, file.path(dataFolder, "hte_contrasts_all.rds"))

racingCapable <- Filter(
  function(x) !is.null(x$data$racing), byPopulation
)
saveRDS(
  racingCapable, file.path(dataFolder, "hte_contrasts_racing.rds")
)

cat(
  "\nContrasts with a RACING dataset (the ones 09.survival.R can run): ",
  if (length(racingCapable) == 0) "none" else paste(names(racingCapable), collapse = ", "),
  "\n", sep = ""
)

# ------------------------------------------------------------
# Every Step 1 learner on the PRIMARY contrast
#
# 08.calibration.R can calibrate every model 07 fitted, not just the
# selected one, if it finds hte_results.rds in the shape 261106 wrote
# it: keys "<set>|<population>|<learner>|<dataset>", and a setContext
# keyed "<set>|<population>". "Population" is the contrast here.
#
# Only the primary contrast is expanded this way. Doing it for all
# six would multiply the output by six for a secondary analysis.
# ------------------------------------------------------------
cat("\nBuilding the all-models calibration input for ", primaryTag, "...\n",
    sep = "")

resultsOut <- list()
contextOut <- list()

step1Context <- step1Results$setContext

for (setName in names(step1Context)) {

  ctx <- step1Context[[setName]]
  ctxKey <- paste(setName, primaryTag, sep = "|")

  ctxData <- list()

  # The dataset restricted to the two arms, built once per predictor
  # set and shared by every learner.
  #
  # No covariate matrix and no nuisance any more. 08 refits its
  # adjusted within-group regression from the named covariate columns
  # of `sub`, so the only thing this loop has to produce is the
  # two-arm subset with W recoded to 0/1.
  for (dsName in names(ctx$data)) {

    armChar <- as.character(ctx$data[[dsName]][[treatmentVar]])
    keep <- which(armChar %in% c(primaryPair[["control"]], primaryPair[["treated"]]))
    if (length(keep) < 40) next

    sub <- ctx$data[[dsName]][keep, , drop = FALSE]

    sub$armCode <- armChar[keep]
    sub[[treatmentVar]] <- factor(
      dplyr::if_else(armChar[keep] == primaryPair[["treated"]], "1", "0"),
      levels = c("0", "1")
    )

    ctxData[[dsName]] <- sub
  }

  if (length(ctxData) == 0) next

  contextOut[[ctxKey]] <- list(
    predictorSet = ctx$predictorSet,
    population = primaryTag,
    populationLabel = primaryTag,
    data = ctxData
  )

  # One entry per learner x dataset, carrying that learner's tau on
  # the same rows.
  for (key in names(step1Results$results)) {

    entry <- step1Results$results[[key]]
    if (is.null(entry$dataset)) next
    if (!identical(entry$predictorSet, setName)) next
    if (is.null(ctxData[[entry$dataset]])) next

    armChar <- as.character(ctx$data[[entry$dataset]][[treatmentVar]])
    keep <- which(armChar %in% c(primaryPair[["control"]], primaryPair[["treated"]]))

    tau <- as.numeric(entry$armOutcomes[keep, primaryPair[["treated"]]]) -
      as.numeric(entry$armOutcomes[keep, primaryPair[["control"]]])

    resultsOut[[paste(setName, primaryTag, entry$learner, entry$dataset, sep = "|")]] <-
      list(
        predictorSet = setName,
        population = primaryTag,
        learner = entry$learner,
        dataset = entry$dataset,
        tau = tau,
        calibration = NULL
      )
  }
}

saveRDS(
  list(
    metrics = step1Results$metrics,
    results = resultsOut,
    setContext = contextOut
  ),
  file.path(dataFolder, "hte_results.rds")
)

message("Contrast bridge done for setting ", currentSetting, ".")
