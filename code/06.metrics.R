# ============================================================
# 06.metrics.R
#
# The HTE evaluation machinery. Everything here works on ONE binary
# contrast, which is what 07b.contrast.R hands it:
#
#   outcomeMetrics          rmse / mae / mape / r2 / calibration of a
#                           predicted outcome against an observed one
#   calibrationForBenefit   grouped calibration for benefit --
#                           unadjusted in RACING, covariate-adjusted
#                           in the RWD, which is the drug-pair arm of
#                           the reference paper's validation
#   cForBenefit             rank concordance for benefit
#
# Step 1 is NOT scored here: it is a four-arm prediction problem and
# 06b.armMetrics.R scores it on the factual prediction. The 261106
# R-decomposition metrics (rmseDecomposed, rLoss) are gone with the
# R-learner they ranked -- y = m(x) + (W - e(x)) tau(x) is a binary
# identity and does not generalise to four arms.
# ============================================================

# ------------------------------------------------------------
# What used to be here: crossFitNuisance(), aipwPseudoOutcome() and
# aipwAte(), removed in 261207.
#
# They existed to draw a SMOOTH calibration-for-benefit curve: the
# AIPW pseudo-outcome is an unbiased individual-level estimate of the
# treatment effect, so smoothing it against predicted tau gave a
# continuous curve without having to choose a number of groups.
#
# It is gone because it is not how the reference paper validates a
# treatment-selection model, and carrying it meant carrying a second,
# independently-fitted set of nuisance models -- m(x), mu0(x), mu1(x)
# and e(x), cross-fitted per contrast per dataset -- whose
# assumptions nothing else in this study depends on, and whose
# propensity term was the only place an inverse probability weight
# appeared anywhere in the project.
#
# Dennis et al, Lancet 2025 estimate the observed benefit two ways,
# and 261207 now does exactly those two and nothing else:
#
#   overall, model-concordant vs model-discordant
#       1:1 matching, and the observed benefit is the UNADJUSTED mean
#       difference between a concordant patient and their matched
#       comparator.  -> 07c.optimalTherapy.R
#
#   one drug-pair comparison
#       "covariate adjustment rather than matching": within each
#       group of predicted benefit, an adjusted linear regression
#       including every predictive and prognostic feature.
#       -> calibrationForBenefit() below, called by 08.calibration.R
#
# So there is no propensity weight and no cross-fitted nuisance left
# in the project. The one remaining propensity is the balancing score
# 07c matches on (fitPropensityModel in 05.learners.R), which is used
# to pair patients and never to weight an outcome.
# ------------------------------------------------------------

# ------------------------------------------------------------
# A. 1-year LDL prediction
# ------------------------------------------------------------
outcomeMetrics <- function(actual, predicted, prefix) {
  calMod <- stats::lm(actual ~ predicted)

  out <- c(
    rmse = rmseFun(actual, predicted),
    mae = maeFun(actual, predicted),
    mape = mapeFun(actual, predicted),
    r2 = r2Fun(actual, predicted),
    calSlope = unname(stats::coef(calMod)[2]),
    calIntercept = unname(stats::coef(calMod)[1])
  )

  names(out) <- paste0(
    prefix,
    toupper(substring(names(out), 1, 1)),
    substring(names(out), 2)
  )
  as.list(out)
}

# ------------------------------------------------------------
# B1. Calibration for benefit, grouped
#
# Within each quantile group of predicted benefit the observed effect
# is estimated as
#   - RCT  : difference in mean 1-year LDL between arms
#   - RWD  : the treatment coefficient of a covariate-adjusted linear
#            model, because treatment is not randomized
#
# The old implementation always passed rwd = FALSE, i.e. it compared
# raw group means even in the observational data.
# ------------------------------------------------------------
calibrationForBenefit <- function(data,
                                  tau,
                                  outcomeVar,
                                  treatmentVar = "W",
                                  groups = 5,
                                  adjust = FALSE,
                                  adjustNumeric = character(0),
                                  adjustCategory = character(0),
                                  minResidualDf = 10) {

  work <- data
  work$.tau <- tau
  work$.y <- as.numeric(work[[outcomeVar]])
  work$.w <- factor(
    as.character(work[[treatmentVar]]),
    levels = c("0", "1")
  )

  work <- work[!is.na(work$.tau) & !is.na(work$.y) & !is.na(work$.w), , drop = FALSE]

  work$.group <- dplyr::ntile(work$.tau, groups)

  rows <- vector("list", groups)

  for (g in seq_len(groups)) {

    groupData <- work[work$.group == g, , drop = FALSE]

    nControl <- sum(groupData$.w == "0")
    nTreated <- sum(groupData$.w == "1")

    # `reason` records WHY a group has no observed effect. Without it,
    # a missing point on the calibration plot cannot be told apart
    # from a group that was never formed -- and the two call for
    # different responses: too few patients in an arm means use fewer,
    # wider groups (calibrationGroupsRwd / calibrationGroupsRct),
    # while a rank-deficient fit means adjust on fewer covariates.
    row <- data.frame(
      group = g,
      n = nrow(groupData),
      nControl = nControl,
      nTreated = nTreated,
      predicted = if (nrow(groupData) > 0) mean(groupData$.tau) else NA_real_,
      observed = NA_real_,
      lower = NA_real_,
      upper = NA_real_,
      nAdjustTerms = NA_integer_,
      reason = NA_character_,
      stringsAsFactors = FALSE
    )

    if (nrow(groupData) == 0) {
      row$reason <- "empty group"
      rows[[g]] <- row
      next
    }

    if (nControl < 2 || nTreated < 2) {

      row$reason <- sprintf(
        "fewer than 2 per arm (control %d, treated %d)", nControl, nTreated
      )

    } else {

      terms <- ".w"

      if (adjust) {
        for (v in adjustNumeric) {
          if (v %in% names(groupData) &&
              length(unique(groupData[[v]])) > 1) {
            terms <- c(terms, v)
          }
        }
        for (v in adjustCategory) {
          if (v %in% names(groupData) &&
              length(unique(stats::na.omit(groupData[[v]]))) > 1) {
            terms <- c(terms, v)
          }
        }
      }

      row$nAdjustTerms <- length(terms) - 1L

      form <- stats::as.formula(
        paste(".y ~", paste(terms, collapse = " + "))
      )

      model <- try(stats::lm(form, data = groupData), silent = TRUE)

      if (inherits(model, "try-error")) {
        row$reason <- paste0(
          "lm failed: ", conditionMessage(attr(model, "condition"))
        )

      } else if (!".w1" %in% names(stats::coef(model))) {
        row$reason <- "no .w1 coefficient (treatment aliased by the adjustment)"

      } else if (is.na(stats::coef(model)[".w1"])) {
        row$reason <- sprintf(
          "rank deficient on the treatment term: %d rows, %d adjustment terms",
          nrow(groupData), length(terms) - 1L
        )

      } else if (any(is.na(stats::coef(model)))) {
        # .w is the FIRST term in the formula, so when the group has
        # fewer rows than parameters lm aliases the LATER covariates
        # and still returns a finite .w1. That number is not the
        # adjusted effect that was asked for -- part of the
        # adjustment silently did not happen -- so it must not be
        # reported as one.
        #
        # This is the failure mode worth guarding: it does not look
        # like a failure. Left alone it puts a wild estimate on the
        # plot with a confidence interval and drags the slope and the
        # ICI with it.
        row$reason <- sprintf(
          "rank deficient: %d rows, %d adjustment terms, %d aliased",
          nrow(groupData), length(terms) - 1L,
          sum(is.na(stats::coef(model)))
        )

      } else if (model$df.residual < minResidualDf) {
        # Full rank but barely. An estimate on 2 residual degrees of
        # freedom is not wrong so much as uninformative, and it enters
        # the size-weighted slope and ICI with the same weight as a
        # well-determined one.
        row$reason <- sprintf(
          "only %d residual df (%d rows, %d adjustment terms); minimum is %d",
          model$df.residual, nrow(groupData), length(terms) - 1L,
          minResidualDf
        )

      } else {
        ci <- suppressMessages(stats::confint.default(model))
        row$observed <- unname(stats::coef(model)[".w1"])
        row$lower <- ci[".w1", 1]
        row$upper <- ci[".w1", 2]
        row$reason <- ""
      }
    }

    rows[[g]] <- row
  }

  result <- dplyr::bind_rows(rows)

  usable <- !is.na(result$observed)

  summaryStats <- if (sum(usable) >= 2) {
    calMod <- stats::lm(
      observed ~ predicted,
      data = result[usable, ],
      weights = result$n[usable]
    )
    list(
      calSlope = unname(stats::coef(calMod)[2]),
      calIntercept = unname(stats::coef(calMod)[1]),
      # Integrated calibration index for benefit: size-weighted mean
      # absolute gap between observed and predicted effect.
      ici = sum(
        result$n[usable] * abs(result$observed[usable] - result$predicted[usable])
      ) / sum(result$n[usable]),
      groupsUsed = sum(usable)
    )
  } else {
    # Slope, intercept and ICI are all fits THROUGH the group points,
    # so one point is not enough for any of them. The group rows
    # still exist and still carry `reason`, which is where to look
    # when this fires.
    list(
      calSlope = NA_real_, calIntercept = NA_real_,
      ici = NA_real_, groupsUsed = sum(usable)
    )
  }

  summaryStats$groupsRequested <- groups
  summaryStats$noObservedReasons <- paste(
    unique(stats::na.omit(result$reason[!usable])), collapse = "; "
  )

  if (sum(usable) < groups) {
    message(sprintf(
      "    calibration: %d of %d groups have no observed effect (%s)",
      groups - sum(usable), groups,
      if (nzchar(summaryStats$noObservedReasons)) {
        summaryStats$noObservedReasons
      } else {
        "reason not recorded"
      }
    ))
  }

  list(table = result, summary = summaryStats)
}

# ------------------------------------------------------------
# B2. C-for-benefit
#
# Patients are matched 1:1 across arms on the rank of their predicted
# benefit. For each matched pair the observed benefit is the
# difference in 1-year LDL and the predicted benefit is the pair mean
# of tau. C-for-benefit is the rank concordance between the two,
# rescaled from Kendall's tau to the 0-1 range so 0.5 is chance.
# ------------------------------------------------------------
cForBenefit <- function(tau, w, y) {

  keep <- !is.na(tau) & !is.na(w) & !is.na(y)
  tau <- tau[keep]
  w <- as.numeric(as.character(w[keep]))
  y <- y[keep]

  idx1 <- which(w == 1)
  idx0 <- which(w == 0)

  if (length(idx1) < 10 || length(idx0) < 10) {
    return(list(
      cForBenefit = NA_real_, kendall = NA_real_,
      spearman = NA_real_, nPairs = 0
    ))
  }

  ord1 <- idx1[order(tau[idx1])]
  ord0 <- idx0[order(tau[idx0])]

  nPairs <- min(length(ord1), length(ord0))

  pick1 <- ord1[round(seq(1, length(ord1), length.out = nPairs))]
  pick0 <- ord0[round(seq(1, length(ord0), length.out = nPairs))]

  pairPredicted <- (tau[pick1] + tau[pick0]) / 2
  pairObserved <- y[pick1] - y[pick0]

  kendall <- suppressWarnings(
    stats::cor(pairPredicted, pairObserved, method = "kendall")
  )
  spearman <- suppressWarnings(
    stats::cor(pairPredicted, pairObserved, method = "spearman")
  )

  list(
    cForBenefit = (kendall + 1) / 2,
    kendall = kendall,
    spearman = spearman,
    nPairs = nPairs
  )
}

# ------------------------------------------------------------
# What used to be here: evaluateLearner(), the 261106 all-in-one
# scorer. It called predictTau() and predictMu(), which were part of
# the 261106 learner file and have no counterpart in 261110 -- the
# four-arm learners expose predictArmOutcomes() instead -- so it
# could only ever have failed with "object 'predictTau' not found".
#
# Step 1 is scored by armModelMetrics() in 06b.armMetrics.R, and
# 08.calibration.R draws its grouped calibration curve from
# calibrationForBenefit() above.
# ------------------------------------------------------------
