# ============================================================
# 07c.optimalTherapy.R
#
# The optimal-therapy validation of Dennis et al, Lancet 2025, on the
# four-arm model from Step 1.
#
#   optimal therapy  the arm with the LOWEST predicted 1-year LDL
#   concordant       the patient received that arm
#   discordant       they did not
#
# The problem this solves: a patient's benefit from being on their
# optimal arm is not observable, because the counterfactual outcome
# on another arm is not observed. The paper's answer is to compare a
# concordant patient with a matched discordant one and read the
# benefit off the pair:
#
#   predicted benefit = Yhat_i(the comparator's arm) - Yhat_i(own arm)
#   observed benefit  = Y_comparator - Y_i
#
# Both are positive when the concordant patient did better. Plotting
# one against the other is a calibration curve for the whole
# four-arm decision rule, which the pairwise contrasts in
# 07b.contrast.R cannot give on their own.
#
# Where this departs from the paper, and why:
#
#   The paper matches on every predictive and prognostic factor by
#   nearest neighbour. At CDM scale that is a distance computation
#   between every concordant and every discordant episode. Here the
#   match is 1:1 nearest-neighbour on the logit of P(concordant | X),
#   a balancing score for the same covariate set, with a caliper.
#   Balance is reported before and after so the substitution can be
#   checked rather than taken on trust.
#
#   RACING is not matched at all. Treatment there is randomized, so
#   concordant and discordant groups are already comparable; matching
#   randomized arms would throw away the one property that makes the
#   comparison clean. 09.survival.R runs the same concordance split
#   on the clinical endpoint.
#
# Output, into the current setting's folders:
#   table/optimal_therapy_benefit.csv        predicted vs observed
#   table/optimal_therapy_deciles_<ds>.csv   by decile of predicted
#   table/optimal_therapy_balance_<ds>.csv   SMD before / after match
#   plot/optimal_therapy_calibration_<ds>.pdf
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

treatmentVar <- config$treatmentVar
outcomeVar <- config$outcomeVar
predictorSet <- bestStep1$predictorSet

cat("\n============================================================\n")
cat("Optimal-therapy validation, setting ", currentSetting, "\n", sep = "")
cat("  model: ", bestStep1$learnerName, " / ",
    bestStep1$predictorSetName, "\n", sep = "")
cat("============================================================\n")

# ------------------------------------------------------------
# 1:1 nearest-neighbour matching on a balancing score
#
# With replacement, as in the reference paper: a discordant episode
# may serve as the comparator for more than one concordant episode.
# That keeps every concordant episode in the analysis instead of
# discarding those that run out of partners, at the cost of
# correlated pairs -- which is why the confidence intervals below
# come from the paired differences and not from a two-sample test.
# ------------------------------------------------------------
matchOnScore <- function(score, isTreated, caliperSd = 0.2) {

  treatedIdx <- which(isTreated)
  controlIdx <- which(!isTreated)

  if (length(treatedIdx) == 0 || length(controlIdx) == 0) return(NULL)

  caliper <- caliperSd * stats::sd(score)
  if (!is.finite(caliper) || caliper <= 0) caliper <- Inf

  controlScore <- score[controlIdx]
  ord <- order(controlScore)
  sortedScore <- controlScore[ord]
  sortedIdx <- controlIdx[ord]

  # Nearest value in a sorted vector: the insertion point and the one
  # before it are the only candidates.
  pos <- findInterval(score[treatedIdx], sortedScore, all.inside = FALSE)

  lower <- pmax(pos, 1L)
  upper <- pmin(pos + 1L, length(sortedScore))

  dLower <- abs(score[treatedIdx] - sortedScore[lower])
  dUpper <- abs(score[treatedIdx] - sortedScore[upper])

  pick <- ifelse(dLower <= dUpper, lower, upper)
  dist <- pmin(dLower, dUpper)

  within <- dist <= caliper

  if (!any(within)) return(NULL)

  data.frame(
    treatedRow = treatedIdx[within],
    controlRow = sortedIdx[pick[within]],
    distance = dist[within],
    stringsAsFactors = FALSE
  )
}

#' Balance of every predictor between two groups, as SMDs.
balanceTable <- function(data, isGroup1, vars, label) {
  rows <- lapply(vars, function(v) {
    data.frame(
      stage = label,
      variable = v,
      smd = standardisedMeanDifference(
        data[[v]], ifelse(isGroup1, "concordant", "discordant")
      ),
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

# ------------------------------------------------------------
# One dataset
# ------------------------------------------------------------
analyseOptimalTherapy <- function(dsName) {

  data <- bestStep1$data[[dsName]]
  armOutcomes <- bestStep1$armOutcomes[[dsName]]

  if (is.null(data) || is.null(armOutcomes)) return(NULL)

  isRct <- identical(dsName, "racing")

  # RACING randomized only two arms, so the rule is restricted to
  # the arms the trial actually offered.
  restrictTo <- if (isRct) config$racingArms else NULL

  received <- as.character(data[[treatmentVar]])
  optimal <- optimalArm(armOutcomes, restrictTo = restrictTo)
  concordant <- received == optimal

  y <- as.numeric(data[[outcomeVar]])

  cat("\n--- ", dsName, " (n = ", nrow(data), ") ---\n", sep = "")
  cat(sprintf(
    "  concordant with predicted optimal therapy: %d (%.1f%%)\n",
    sum(concordant), 100 * mean(concordant)
  ))

  if (sum(concordant) < 25 || sum(!concordant) < 25) {
    cat("  too few episodes on one side; skipped\n")
    return(NULL)
  }

  predictorVars <- c(predictorSet$numeric, predictorSet$category)

  balanceBefore <- balanceTable(data, concordant, predictorVars, "before")

  if (isRct) {

    # Randomized: compare the groups directly. Pairing is neither
    # needed nor desirable.
    meanConcordant <- mean(y[concordant])
    meanDiscordant <- mean(y[!concordant])

    tt <- stats::t.test(y[!concordant], y[concordant])

    observedBenefit <- unname(diff(c(meanConcordant, meanDiscordant)))
    observedLower <- unname(tt$conf.int[1])
    observedUpper <- unname(tt$conf.int[2])

    # Predicted benefit of being on the optimal arm rather than the
    # other trial arm, for everyone.
    otherArm <- vapply(
      seq_along(optimal),
      function(i) setdiff(config$racingArms, optimal[i])[1],
      character(1)
    )
    predictedBenefit <- armOutcomes[cbind(
      seq_along(otherArm), match(otherArm, colnames(armOutcomes))
    )] - armOutcomes[cbind(
      seq_along(optimal), match(optimal, colnames(armOutcomes))
    )]

    pairFrame <- data.frame(
      predicted = as.numeric(predictedBenefit),
      concordant = concordant,
      y = y,
      stringsAsFactors = FALSE
    )

    balanceAfter <- balanceBefore
    balanceAfter$stage <- "randomized (no matching)"

    nPairs <- NA_integer_

  } else {

    # Balancing score for concordance.
    #
    # Seeded from the setting and the dataset, so this file re-run on
    # its own reproduces the same cross-fitted score and therefore
    # the same matched pairs -- matchOnScore() itself draws no random
    # numbers, so the score is the only thing that could move.
    designSpec <- bestStep1$designSpec
    X <- applyDesignSpec(data, designSpec)$X

    psFit <- try(
      fitPropensityModel(
        X, as.numeric(concordant),
        alpha = 1, kFolds = config$kFolds, trim = config$pHatTrim,
        seed = seedFor(
          "concordance", currentSetting, dsName, base = config$modelSeed
        )
      ),
      silent = TRUE
    )

    if (inherits(psFit, "try-error")) {
      cat("  concordance model failed: ",
          conditionMessage(attr(psFit, "condition")), "\n", sep = "")
      return(NULL)
    }

    score <- stats::qlogis(psFit$pHatCv)

    pairs <- matchOnScore(score, concordant, caliperSd = 0.2)

    if (is.null(pairs) || nrow(pairs) < 25) {
      cat("  matching produced too few pairs; skipped\n")
      return(NULL)
    }

    nPairs <- nrow(pairs)
    cat(sprintf(
      "  matched %d of %d concordant episodes (%.1f%%)\n",
      nPairs, sum(concordant), 100 * nPairs / sum(concordant)
    ))

    matchedData <- data[c(pairs$treatedRow, pairs$controlRow), , drop = FALSE]
    matchedIsConcordant <- c(
      rep(TRUE, nrow(pairs)), rep(FALSE, nrow(pairs))
    )

    balanceAfter <- balanceTable(
      matchedData, matchedIsConcordant, predictorVars, "after"
    )

    # Predicted benefit, read on the CONCORDANT patient: their
    # outcome under the comparator's arm minus under their own.
    comparatorArm <- received[pairs$controlRow]
    ownArm <- received[pairs$treatedRow]

    predictedBenefit <-
      armOutcomes[cbind(pairs$treatedRow, match(comparatorArm, colnames(armOutcomes)))] -
      armOutcomes[cbind(pairs$treatedRow, match(ownArm, colnames(armOutcomes)))]

    observedBenefitVec <- y[pairs$controlRow] - y[pairs$treatedRow]

    tt <- stats::t.test(observedBenefitVec)

    observedBenefit <- unname(tt$estimate)
    observedLower <- unname(tt$conf.int[1])
    observedUpper <- unname(tt$conf.int[2])

    pairFrame <- data.frame(
      predicted = as.numeric(predictedBenefit),
      observed = as.numeric(observedBenefitVec),
      stringsAsFactors = FALSE
    )
  }

  worstAfter <- max(balanceAfter$smd, na.rm = TRUE)
  cat(sprintf(
    "  largest SMD before %.3f, after %.3f\n",
    max(balanceBefore$smd, na.rm = TRUE), worstAfter
  ))
  if (is.finite(worstAfter) && worstAfter > 0.1 && !isRct) {
    message(
      "    Residual imbalance above 0.1 after matching in ", dsName,
      "; the observed benefit below is still partly confounded."
    )
  }

  balance <- dplyr::bind_rows(balanceBefore, balanceAfter)
  balance$dataset <- dsName
  balance$setting <- currentSetting
  saveTable(balance, paste0("optimal_therapy_balance_", dsName))

  # ---- deciles of predicted benefit ----------------------------
  decileTable <- NULL

  if (!isRct) {

    pairFrame$decile <- dplyr::ntile(pairFrame$predicted, 10)

    decileTable <- pairFrame %>%
      dplyr::group_by(decile) %>%
      dplyr::summarise(
        n = dplyr::n(),
        predicted = mean(predicted),
        observed = mean(observed),
        se = stats::sd(observed) / sqrt(dplyr::n()),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        lower = observed - 1.96 * se,
        upper = observed + 1.96 * se,
        dataset = dsName,
        setting = currentSetting
      )

  } else {

    pairFrame$decile <- dplyr::ntile(pairFrame$predicted, 10)

    decileTable <- pairFrame %>%
      dplyr::group_by(decile) %>%
      dplyr::summarise(
        n = dplyr::n(),
        nConcordant = sum(concordant),
        predicted = mean(predicted),
        observed = if (sum(concordant) > 0 && sum(!concordant) > 0) {
          mean(y[!concordant]) - mean(y[concordant])
        } else {
          NA_real_
        },
        # var() of a single observation is NA, so a decile with one
        # patient on either side gets no interval rather than an
        # error bar drawn from nothing.
        se = if (sum(concordant) >= 2 && sum(!concordant) >= 2) {
          sqrt(
            stats::var(y[!concordant]) / sum(!concordant) +
              stats::var(y[concordant]) / sum(concordant)
          )
        } else {
          NA_real_
        },
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        lower = observed - 1.96 * se,
        upper = observed + 1.96 * se,
        dataset = dsName,
        setting = currentSetting
      )
  }

  saveTable(decileTable, paste0("optimal_therapy_deciles_", dsName))

  # ---- calibration plot ----------------------------------------
  plotTable <- decileTable[is.finite(decileTable$observed), , drop = FALSE]

  if (nrow(plotTable) >= 2) {

    lim <- range(
      c(plotTable$predicted, plotTable$lower, plotTable$upper, 0),
      na.rm = TRUE
    )
    pad <- 0.1 * diff(lim)
    lim <- c(lim[1] - pad, lim[2] + pad)

    p <- ggplot2::ggplot(
      plotTable, ggplot2::aes(x = predicted, y = observed)
    ) +
      ggplot2::geom_abline(
        intercept = 0, slope = 1,
        linetype = "dashed", colour = "grey60", linewidth = 0.8
      ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = lower, ymax = upper),
        width = 0.02 * diff(lim), colour = "#B24745"
      ) +
      ggplot2::geom_point(size = 2.6, colour = "#B24745") +
      ggplot2::coord_cartesian(xlim = lim, ylim = lim) +
      ggplot2::labs(
        title = paste0(
          "Optimal-therapy benefit - ", dsName,
          " (setting ", currentSetting, ")"
        ),
        subtitle = sprintf(
          "%s | mean predicted %.3f, mean observed %.3f (95%% CI %.3f to %.3f) %s%s",
          bestStep1$learnerName,
          mean(pairFrame$predicted), observedBenefit,
          observedLower, observedUpper,
          currentOutcomeSpec(config)$unit,
          if (isRct) " | randomized, unmatched" else " | 1:1 matched"
        ),
        x = paste0(
          "Predicted benefit of optimal therapy (",
          currentOutcomeSpec(config)$unit, ")"
        ),
        y = paste0(
          "Observed benefit (", currentOutcomeSpec(config)$unit, ")"
        )
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 13, face = "bold"),
        plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30")
      )

    savePlot(p, paste0("optimal_therapy_calibration_", dsName))
  }

  data.frame(
    setting = currentSetting,
    dataset = dsName,
    n = nrow(data),
    nConcordant = sum(concordant),
    percentConcordant = 100 * mean(concordant),
    nPairs = nPairs,
    randomized = isRct,
    meanPredictedBenefit = mean(pairFrame$predicted),
    observedBenefit = observedBenefit,
    observedLower = observedLower,
    observedUpper = observedUpper,
    maxSmdBefore = max(balanceBefore$smd, na.rm = TRUE),
    maxSmdAfter = worstAfter,
    stringsAsFactors = FALSE
  )
}

summaryRows <- list()

for (dsName in names(bestStep1$armOutcomes)) {
  row <- try(analyseOptimalTherapy(dsName), silent = TRUE)
  if (inherits(row, "try-error")) {
    message(
      "  optimal-therapy analysis failed on ", dsName, ": ",
      conditionMessage(attr(row, "condition"))
    )
    next
  }
  if (!is.null(row)) summaryRows[[dsName]] <- row
}

if (length(summaryRows) > 0) {
  optimalSummary <- dplyr::bind_rows(summaryRows)
  saveTable(optimalSummary, "optimal_therapy_benefit")

  cat("\n=== Optimal-therapy benefit ===\n")
  cat("Positive = the concordant group reached a lower 1-year LDL.\n")
  print(as.data.frame(optimalSummary), digits = 3, row.names = FALSE)
} else {
  message("No dataset supported the optimal-therapy analysis.")
}

message("Optimal-therapy validation done for setting ", currentSetting, ".")
