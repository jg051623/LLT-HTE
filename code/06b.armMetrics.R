# ============================================================
# 06b.armMetrics.R
#
# Step 1 scoring: how well does a model predict 1-year LDL?
#
# This is a separate file from 06.metrics.R on purpose. 06.metrics.R
# is the 261106 HTE machinery (calibration for benefit, c-for-benefit,
# AIPW) and is copied here untouched, because 08 and 09 are used
# unchanged. Everything four-arm lives here.
#
# The only quantity that can be checked against an observed outcome
# is the FACTUAL prediction: the predicted 1-year LDL under the arm
# the patient actually received. Predictions for the other three arms
# are counterfactual and have no observed counterpart at the patient
# level -- which is exactly why Step 2 exists.
#
# Reported per model x dataset:
#   rmseOwn / maeOwn / mapeOwn / r2Own      factual prediction error
#   calSlopeOwn / calInterceptOwn           calibration of that prediction
#   rmse<Arm> and rmseWorstArm              per-arm error, and the worst
#                                           of them -- a model can look
#                                           good overall and be useless
#                                           on the smallest arm
#   propOptimal<Arm>                        share of patients for whom
#                                           each arm is predicted optimal
#   propConcordant                          share who received the arm
#                                           predicted optimal for them
#   meanBenefitVsReceived                   mean predicted LDL reduction
#                                           if everyone moved to their
#                                           predicted optimal arm
# ============================================================

#' Optimal arm per patient: the one with the LOWEST predicted LDL.
#'
#' @param armOutcomes  n x K matrix from predictArmOutcomes()
#' @param restrictTo   arm codes to choose among; NULL for all of
#'   them. RACING only contains two of the four arms, so there the
#'   rule is restricted to the arms the trial actually offered.
#' @return character vector of arm codes, length n
optimalArm <- function(armOutcomes, restrictTo = NULL) {

  mat <- armOutcomes

  if (!is.null(restrictTo)) {
    missingArms <- setdiff(restrictTo, colnames(mat))
    if (length(missingArms) > 0) {
      stop(
        "optimalArm: restrictTo names arm(s) with no prediction: ",
        paste(missingArms, collapse = ", ")
      )
    }
    mat <- mat[, restrictTo, drop = FALSE]
  }

  if (ncol(mat) < 1) stop("optimalArm: no arms to choose among.")

  colnames(mat)[max.col(-mat, ties.method = "first")]
}

#' Predicted LDL under a named arm, per patient.
armPrediction <- function(armOutcomes, arm) {
  if (!arm %in% colnames(armOutcomes)) {
    stop("armPrediction: no prediction column for arm '", arm, "'.")
  }
  as.numeric(armOutcomes[, arm])
}

#' Predicted benefit of moving each patient to a named target arm.
#'
#' Benefit is reported the way LDL works: a NEGATIVE number means the
#' target arm is predicted to give a lower 1-year LDL than the
#' reference arm, i.e. it is better.
predictedContrast <- function(armOutcomes, control, treated) {
  armPrediction(armOutcomes, treated) - armPrediction(armOutcomes, control)
}

# ============================================================
# Step 1 metrics for one model on one dataset
# ============================================================
armModelMetrics <- function(fit,
                            data,
                            config,
                            datasetName = "",
                            predictorSetName = "",
                            learnerName = "",
                            restrictTo = NULL) {

  y <- as.numeric(data[[config$outcomeVar]])
  w <- as.character(data[[config$treatmentVar]])

  armOutcomes <- predictArmOutcomes(fit, data)
  yHat <- factualPrediction(armOutcomes, w)

  ownMetrics <- outcomeMetrics(y, yHat, "own")

  armCodes <- colnames(armOutcomes)

  # Per-arm factual error. An arm with no patients in this dataset
  # gets NA rather than a silent 0.
  perArmRmse <- vapply(armCodes, function(a) {
    idx <- which(w == a)
    if (length(idx) < 2) return(NA_real_)
    rmseFun(y[idx], yHat[idx])
  }, numeric(1))

  perArmN <- vapply(armCodes, function(a) sum(w == a), integer(1))

  best <- optimalArm(armOutcomes, restrictTo = restrictTo)

  propOptimal <- vapply(armCodes, function(a) mean(best == a), numeric(1))

  # How much lower the optimal arm's prediction is than the received
  # arm's, per patient. Zero for a patient already on their predicted
  # optimal arm, and non-negative whenever the received arm is one of
  # the arms the rule chose among -- which holds for every dataset
  # here, RACING included, because restrictTo is exactly the set of
  # arms that dataset contains. It could go negative only if an arm
  # were excluded from restrictTo while patients on it stayed in.
  benefitVsReceived <- yHat - armOutcomes[cbind(
    seq_along(best), match(best, armCodes)
  )]

  metrics <- tibble::tibble(
    predictorSet = predictorSetName,
    learner = learnerName,
    family = fit$family,
    engine = fit$engine,
    design = fit$design,
    dataset = datasetName,
    n = nrow(data),

    rmseOwn = ownMetrics$ownRmse,
    maeOwn = ownMetrics$ownMae,
    mapeOwn = ownMetrics$ownMape,
    r2Own = ownMetrics$ownR2,
    calSlopeOwn = ownMetrics$ownCalSlope,
    calInterceptOwn = ownMetrics$ownCalIntercept,

    rmseWorstArm = suppressWarnings(max(perArmRmse, na.rm = TRUE)),
    rmseBestArm = suppressWarnings(min(perArmRmse, na.rm = TRUE)),

    propConcordant = mean(best == w),
    # Mean predicted LDL reduction available by moving everyone to
    # their predicted optimal arm. >= 0 by construction.
    meanBenefitVsReceived = mean(benefitVsReceived)
  )

  # Per-arm columns, named by arm so the table reads without a key.
  for (a in armCodes) {
    metrics[[paste0("rmse_", a)]] <- unname(perArmRmse[[a]])
    metrics[[paste0("n_", a)]] <- unname(perArmN[[a]])
    metrics[[paste0("propOptimal_", a)]] <- unname(propOptimal[[a]])
    metrics[[paste0("meanPredicted_", a)]] <- mean(armOutcomes[, a])
  }

  # An infinite worst-arm RMSE means every arm was empty or
  # single-row; report it as missing rather than as Inf.
  if (!is.finite(metrics$rmseWorstArm)) metrics$rmseWorstArm <- NA_real_
  if (!is.finite(metrics$rmseBestArm)) metrics$rmseBestArm <- NA_real_

  list(
    metrics = metrics,
    armOutcomes = armOutcomes,
    factual = yHat,
    optimalArm = best
  )
}

# ============================================================
# Predicted-optimal-therapy summary, by subgroup
#
# The reference paper's Figure 3: what share of patients each arm is
# optimal for, overall and across quartiles / levels of each
# predictor. This is descriptive output, not a performance metric.
# ============================================================
optimalTherapyBySubgroup <- function(data, optimal, predictorSet,
                                     datasetName = "") {

  work <- data
  work$.optimal <- optimal

  rows <- list()

  addRows <- function(groupLabel, groupValue) {
    tab <- table(groupValue, work$.optimal)
    prop <- prop.table(tab, margin = 1)

    for (lev in rownames(prop)) {
      for (a in colnames(prop)) {
        rows[[length(rows) + 1]] <<- data.frame(
          dataset = datasetName,
          variable = groupLabel,
          level = lev,
          arm = a,
          n = as.integer(tab[lev, a]),
          nLevel = as.integer(sum(tab[lev, ])),
          percent = 100 * as.numeric(prop[lev, a]),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  addRows("Overall", rep("Overall", nrow(work)))

  for (v in predictorSet$category) {
    if (!v %in% names(work)) next
    addRows(v, as.character(work[[v]]))
  }

  for (v in predictorSet$numeric) {
    if (!v %in% names(work)) next
    x <- as.numeric(work[[v]])
    if (length(unique(stats::na.omit(x))) < 4) next
    q <- try(
      cut(
        x,
        breaks = stats::quantile(x, probs = seq(0, 1, 0.25), na.rm = TRUE),
        include.lowest = TRUE
      ),
      silent = TRUE
    )
    if (inherits(q, "try-error")) next
    addRows(v, as.character(q))
  }

  dplyr::bind_rows(rows)
}
