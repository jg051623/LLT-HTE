# ============================================================
# 09.survival.R
# Clinical outcomes in RACING, stratified by the predicted 1-year LDL
# treatment benefit from the model selected in 07 (requirement 3).
#
# Only RACING is used: the OMOP extract in this study carries the
# 1-year LDL outcome, not adjudicated cardiovascular events.
#
# The analysis is NOT a concordance statistic. Predicted tau splits
# RACING into two groups at a cut-point taken from the configuration
# (analysisConfig$benefitCutPoint; tau is the predicted 1-year LDL
# difference, so a negative tau means the combination lowers LDL more):
#
#   tau <= cut-point  ->  higher predicted benefit  (HPB, panel A)
#   tau >  cut-point  ->  lower  predicted benefit  (LPB, panel B)
#
# and inside each group the two randomized arms are compared on the
# primary endpoint. That keeps every comparison a randomized one.
#
# Analyses
#   1. Arms compared within the HPB and the LPB group
#        KM / cumulative incidence, log-rank, unadjusted and adjusted
#        Cox, Kaplan-Meier absolute risk difference at the horizon
#   2. Treatment concordant with the prediction vs discordant
#   3. Interaction test: does the arm effect differ between the two
#      groups (the actual HTE question; a difference between two
#      within-group hazard ratios is not itself evidence of HTE)
#   4. The same HPB vs LPB comparison at the other cut-points named in
#      the configuration (fixed values and tau quantiles)
#   5. Secondary time-to-event outcomes, by group and arm
#   6. The same comparisons restricted to participants whose
#      ACHIEVED 1-year LDL stayed at or above each threshold in
#      analysisConfig$survivalLdlSubgroups. Exploratory: 1-year LDL
#      is post-randomisation, so conditioning on it breaks the
#      randomisation rather than slicing it.
#
# Changes relative to 261016/R/Survival.R
#  - the whole file was duplicated verbatim; it is written once here
#  - time at risk comes from the censoring-aware primaryEventDays
#    built in 03, not a hard-coded 1095 days for every non-event
#  - the cut-point, the group labels, the arm labels and the KM plot
#    scales all come from 01.config.R; nothing about the split is
#    written into the code
#  - group labels follow the W coding instead of being positional
# ============================================================

suppressPackageStartupMessages({
  library(survival)
})

hasSurvminer <- requireNamespace("survminer", quietly = TRUE)
if (!hasSurvminer) {
  warning("survminer is not installed; KM plots will be skipped.")
}

config <- analysisConfig

timeVar <- config$survivalTimeVar
eventVar <- config$survivalEventVar

# The threshold that defines HPB vs LPB is NOT a constant here. By
# default it is a quantile of predicted benefit in RACING, so it can
# only be resolved once that population's tau is in hand -- which
# happens inside the population loop below, via
# resolveBenefitCutPoint(). See the note on benefitCutPointMode in
# 01.config.R for why a quantile rather than a clinical number.
#
# This is the fallback for the blocks that run before the loop, and
# the value used throughout when benefitCutPointMode is "fixed". It
# is on THIS setting's outcome scale: tau is a difference in mg/dL
# under the `ldl` outcome and a difference of log ratios under
# `lnRatio`.
benefitCut <- currentBenefitCutPoint(config)

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a

riskDifference <- function(x1, x0, n1, n0, confLevel = 0.95) {
  p1 <- x1 / n1
  p0 <- x0 / n0
  rd <- p1 - p0

  z <- stats::qnorm(1 - (1 - confLevel) / 2)
  se <- sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)

  list(
    estimate = rd,
    conf.int = c(rd - z * se, rd + z * se),
    p.value = 2 * (1 - stats::pnorm(abs(rd / se)))
  )
}

#' Censoring-aware absolute risk difference at a fixed horizon.
#'
#' The crude proportion-based risk difference assumes everyone was
#' followed to the horizon. 105 RACING patients were not (see 03), so
#' the primary absolute risk difference is taken from the
#' Kaplan-Meier cumulative incidence at `horizon`, with Greenwood
#' standard errors.
kmRiskDifference <- function(data, exposure, timeVar, eventVar,
                             horizon, confLevel = 0.95) {

  form <- survFormula(timeVar, eventVar, exposure)
  fit <- eval(bquote(survival::survfit(.(form), data = data)))
  s <- summary(fit, times = horizon, extend = TRUE)

  # summary() orders strata as survfit does; map by stratum label.
  strataNames <- as.character(s$strata)
  risk <- 1 - s$surv
  seSurv <- s$std.err

  levelsSeen <- sort(unique(as.character(data[[exposure]])))
  if (length(levelsSeen) < 2 || length(risk) < 2) {
    return(list(
      estimate = NA_real_, conf.int = c(NA_real_, NA_real_),
      p.value = NA_real_, risk0 = NA_real_, risk1 = NA_real_
    ))
  }

  idx0 <- grep(paste0("=", levelsSeen[1], "$"), strataNames)[1]
  idx1 <- grep(paste0("=", levelsSeen[2], "$"), strataNames)[1]

  if (is.na(idx0) || is.na(idx1)) {
    idx0 <- 1
    idx1 <- 2
  }

  rd <- risk[idx1] - risk[idx0]
  se <- sqrt(seSurv[idx1]^2 + seSurv[idx0]^2)
  z <- stats::qnorm(1 - (1 - confLevel) / 2)

  list(
    estimate = rd,
    conf.int = c(rd - z * se, rd + z * se),
    p.value = if (se > 0) 2 * (1 - stats::pnorm(abs(rd / se))) else NA_real_,
    risk0 = risk[idx0],
    risk1 = risk[idx1]
  )
}

survFormula <- function(timeVar, eventVar, rhs) {
  stats::as.formula(
    paste0("Surv(", timeVar, ", ", eventVar, ") ~ ", rhs)
  )
}

#' Unadjusted + adjusted Cox and absolute risk difference for one
#' exposure variable in one dataset.
coxSummary <- function(data, exposure, covariates, timeVar, eventVar,
                       stratumLabel) {

  n <- nrow(data)
  exposureValues <- sort(unique(as.numeric(as.character(data[[exposure]]))))

  if (length(exposureValues) < 2 || n < 20) {
    return(NULL)
  }

  logRank <- survival::survdiff(
    survFormula(timeVar, eventVar, exposure), data = data
  )
  logRankP <- 1 - stats::pchisq(logRank$chisq, length(logRank$n) - 1)

  coxUnadj <- survival::coxph(
    survFormula(timeVar, eventVar, exposure), data = data
  )

  usableCov <- covariates[vapply(covariates, function(v) {
    v %in% names(data) &&
      length(unique(stats::na.omit(data[[v]]))) > 1
  }, logical(1))]

  nEvents <- sum(data[[eventVar]] == 1, na.rm = TRUE)

  # Count the parameters the adjusted model will actually spend, so
  # events per variable can be reported rather than guessed at.
  nParams <- 1 + sum(vapply(usableCov, function(v) {
    if (is.factor(data[[v]])) {
      length(levels(droplevels(data[[v]]))) - 1
    } else {
      1
    }
  }, numeric(1)))

  epv <- if (nParams > 0) nEvents / nParams else NA_real_

  coxAdj <- if (length(usableCov) > 0 && nEvents > nParams) {
    try(
      survival::coxph(
        survFormula(
          timeVar, eventVar,
          paste(c(exposure, usableCov), collapse = " + ")
        ),
        data = data
      ),
      silent = TRUE
    )
  } else {
    NULL
  }

  if (!is.null(coxAdj) && !inherits(coxAdj, "try-error") &&
      !is.na(epv) && epv < 10) {
    message(sprintf(
      "    %s: adjusted Cox has %.1f events per parameter (%d events, %d parameters); treat it as unstable.",
      stratumLabel, epv, nEvents, nParams
    ))
  }

  g1 <- data[as.character(data[[exposure]]) == as.character(exposureValues[2]), ]
  g0 <- data[as.character(data[[exposure]]) == as.character(exposureValues[1]), ]

  # Primary: Kaplan-Meier cumulative incidence at the horizon.
  rdKm <- kmRiskDifference(
    data, exposure, timeVar, eventVar,
    horizon = config$survivalMaxDays
  )

  # Secondary: crude proportions, which ignore censoring.
  rdCrude <- riskDifference(
    sum(g1[[eventVar]] == 1), sum(g0[[eventVar]] == 1),
    nrow(g1), nrow(g0)
  )

  unadjRow <- summary(coxUnadj)$coefficients[1, ]
  unadjCi <- summary(coxUnadj)$conf.int[1, ]

  out <- data.frame(
    stratum = stratumLabel,
    exposure = exposure,
    n = n,
    nEvents = nEvents,
    eventsPerParameter = epv,
    nGroup0 = nrow(g0),
    nGroup1 = nrow(g1),
    events0 = sum(g0[[eventVar]] == 1),
    events1 = sum(g1[[eventVar]] == 1),
    hrUnadjusted = unname(unadjCi[1]),
    hrUnadjustedLower = unname(unadjCi[3]),
    hrUnadjustedUpper = unname(unadjCi[4]),
    pUnadjusted = unname(unadjRow[5]),
    logRankP = logRankP,
    kmRisk0 = 100 * rdKm$risk0,
    kmRisk1 = 100 * rdKm$risk1,
    riskDifference = 100 * rdKm$estimate,
    riskDifferenceLower = 100 * rdKm$conf.int[1],
    riskDifferenceUpper = 100 * rdKm$conf.int[2],
    riskDifferenceP = rdKm$p.value,
    riskDifferenceCrude = 100 * rdCrude$estimate,
    hrAdjusted = NA_real_,
    hrAdjustedLower = NA_real_,
    hrAdjustedUpper = NA_real_,
    pAdjusted = NA_real_,
    stringsAsFactors = FALSE
  )

  if (!is.null(coxAdj) && !inherits(coxAdj, "try-error")) {
    adjCi <- summary(coxAdj)$conf.int
    adjCoef <- summary(coxAdj)$coefficients
    out$hrAdjusted <- unname(adjCi[1, 1])
    out$hrAdjustedLower <- unname(adjCi[1, 3])
    out$hrAdjustedUpper <- unname(adjCi[1, 4])
    out$pAdjusted <- unname(adjCoef[1, 5])
  }

  list(
    table = out,
    coxUnadjusted = coxUnadj,
    coxAdjusted = coxAdj,
    logRank = logRank,
    riskDifferenceKm = rdKm,
    riskDifferenceCrude = rdCrude
  )
}

#' Cumulative-incidence plot with a risk table, as a percentage.
#'
#' Scales come from 01.config.R. yMax is raised automatically if a
#' curve would otherwise be clipped: a cumulative incidence drawn
#' against a too-short axis looks like a flat curve rather than a
#' missing one.
kmPlot <- function(data, exposure, timeVar, eventVar, title,
                   legendLabels, annotation = NULL,
                   yMax = config$survivalPlotYMax,
                   breakDays = config$survivalPlotBreakDays,
                   breakY = config$survivalPlotBreakY) {

  if (!hasSurvminer) return(NULL)

  if (is.null(yMax)) yMax <- 0.3
  if (is.null(breakDays)) breakDays <- 365
  if (is.null(breakY)) breakY <- 0.05

  form <- survFormula(timeVar, eventVar, exposure)

  # survminer reads the formula back out of fit$call, so the formula
  # has to be substituted into the call rather than passed as a local
  # variable. Without bquote(), fit$call$formula is the symbol `form`
  # and ggsurvplot() fails with
  # "object of type 'symbol' is not subsettable".
  fit <- eval(bquote(survival::survfit(.(form), data = data)))

  observedMax <- suppressWarnings(max(
    1 - summary(fit, times = config$survivalMaxDays, extend = TRUE)$surv,
    na.rm = TRUE
  ))

  if (is.finite(observedMax) && observedMax > yMax) {
    yMax <- min(1, ceiling(observedMax / breakY) * breakY)
    message(sprintf(
      "    y-axis raised to %.2f: cumulative incidence reaches %.2f.",
      yMax, observedMax
    ))
  }

  p <- survminer::ggsurvplot(
    fit = fit,
    data = data,
    conf.int = FALSE,
    pval = FALSE,
    censor = FALSE,
    break.time.by = breakDays,
    risk.table.col = "strata",
    ggtheme = ggpubr::theme_classic2(base_size = 12),
    palette = c("#374E55", "#B24745"),
    fun = "event",
    xlim = c(0, config$survivalMaxDays),
    risk.table = TRUE,
    risk.table.pos = "out",
    risk.table.y.text.col = FALSE,
    risk.table.fontsize = 4.5,
    title = title,
    legend.labs = legendLabels,
    legend.title = "",
    ylab = "Cumulative incidence (%)",
    xlab = "Time (days)",
    font.x = c(12, "plain", "black"),
    font.y = c(13, "plain", "black"),
    font.tickslab = c(12, "plain", "black")
  )

  # survfit works on the 0-1 scale, so the labels are rescaled rather
  # than the data; the risk difference in the annotation is on the
  # same percentage scale.
  p$plot <- p$plot +
    ggplot2::scale_y_continuous(
      labels = function(x) x * 100,
      limits = c(0, yMax),
      breaks = seq(0, yMax, by = breakY)
    )

  if (!is.null(annotation)) {
    p$plot <- p$plot +
      ggplot2::annotate(
        "text",
        x = config$survivalMaxDays / 2, y = yMax,
        hjust = 0.5, vjust = 1.1, size = 3.8,
        label = annotation
      )
  }

  p$plot <- p$plot +
    ggplot2::theme(
      legend.text = ggplot2::element_text(size = 12),
      plot.title = ggplot2::element_text(size = 15, face = "bold")
    )

  p$table <- p$table +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 12),
      axis.text.x = ggplot2::element_text(size = 12),
      axis.title.x = ggplot2::element_text(size = 12),
      text = ggplot2::element_text(size = 12)
    )

  p
}

#' Write a ggsurvplot to output/plot. A fileName with a directory in
#' it ("survival/xxx") lands in that subfolder of output/plot, which
#' is where the sensitivity cut-points go so they do not bury the
#' primary figures.
saveSurvPlot <- function(survObject, fileName, width = 6.5, height = 7) {
  if (is.null(survObject)) return(invisible(NULL))

  subFolder <- dirname(fileName)
  targetDir <- if (identical(subFolder, ".")) {
    plotFolder
  } else {
    file.path(plotFolder, subFolder)
  }
  dir.create(targetDir, recursive = TRUE, showWarnings = FALSE)

  path <- file.path(targetDir, paste0("surv_", basename(fileName), ".pdf"))
  grDevices::pdf(path, width = width, height = height)
  print(survObject, newpage = FALSE)
  grDevices::dev.off()
  message("Saved: ", path)
  invisible(path)
}

formatP <- function(p) {
  if (length(p) == 0 || is.na(p)) return("NA")
  if (p < 0.001) return("< .001")
  paste0("= ", sub("^0", "", sprintf("%.3f", p)))
}

#' Likelihood-ratio p-value out of an anova.coxph table.
#'
#' The column has been renamed across survival releases: 3.2.13 calls
#' it "P(>|Chi|)" and 3.7.0 calls it "Pr(>|Chi|)". Asking for either
#' name directly returns NULL on the other version, and signif(NULL)
#' then stops the whole script with "non-numeric argument to
#' mathematical function", so the column is matched on its shape.
lrtPValue <- function(anovaTable) {
  col <- grep("^P", names(anovaTable), value = TRUE)
  col <- col[grepl("Chi", col, fixed = TRUE)]
  if (length(col) == 0) {
    warning(
      "No p-value column in the anova table (columns: ",
      paste(names(anovaTable), collapse = ", "), ")."
    )
    return(NA_real_)
  }
  as.numeric(anovaTable[[col[1]]][nrow(anovaTable)])
}

#' Predicted-benefit group from the predicted 1-year LDL effect.
#'
#' tau = E[LDL | combination] - E[LDL | high-intensity statin], so a
#' negative tau means the combination lowers LDL more and patients at
#' or below the cut-point are the higher-predicted-benefit group.
benefitGroupFactor <- function(tau, cutPoint) {
  factor(
    ifelse(tau <= cutPoint, "higher", "lower"),
    levels = c("higher", "lower")
  )
}

#' File-name-safe tag for a cut-point: 0 -> cut0p000, -3.5 -> cutm3p500.
#'
#' Three decimals, which is the precision the cut-points are rounded
#' to below, so two different cut-points can never collide on one
#' file name and silently overwrite each other's figure.
cutPointTag <- function(cutPoint) {
  txt <- formatC(round(cutPoint, 3), format = "f", digits = 3)
  paste0("cut", gsub("\\.", "p", gsub("-", "m", txt)))
}

#' Compare the two randomized arms inside each predicted-benefit
#' group, at one cut-point.
#'
#' This is the primary analysis: the cut-point only decides who is in
#' which group, and the contrast inside a group is still the
#' randomized one. Returns one table row per group.
analyseBenefitCutPoint <- function(data, cutPoint, covariates,
                                   timeVar, eventVar,
                                   fileSuffix = "",
                                   plotSubfolder = NULL,
                                   makePlots = TRUE) {

  groupLabels <- config$survivalGroupLabels
  if (is.null(groupLabels)) {
    groupLabels <- c(
      higher = "Higher predicted benefit (HPB)",
      lower = "Lower predicted benefit (LPB)"
    )
  }

  armLabels <- config$survivalArmLabels
  if (is.null(armLabels)) {
    armLabels <- c("High-intensity statin", "Moderate statin + ezetimibe")
  }

  panels <- c(higher = "(A)", lower = "(B)")
  fileNames <- c(higher = "hpb_group", lower = "lpb_group")
  minN <- config$survivalMinGroupSize
  if (is.null(minN)) minN <- 50

  work <- data
  work$benefitGroup <- benefitGroupFactor(work$tauHat, cutPoint)

  cat("\n--- Predicted-benefit groups at cut-point ",
      sprintf("%.3f", cutPoint), " ---\n", sep = "")
  print(table(benefitGroup = work$benefitGroup, arm = work$W))

  rows <- list()
  results <- list()
  plots <- list()

  for (gName in c("higher", "lower")) {

    groupData <- work[work$benefitGroup == gName, , drop = FALSE]
    label <- unname(groupLabels[[gName]])

    cat("\n  ", label, " (n = ", nrow(groupData), ")\n", sep = "")

    if (nrow(groupData) < minN) {
      cat("    fewer than ", minN, " patients; skipped\n", sep = "")
      next
    }

    res <- coxSummary(
      data = groupData,
      exposure = "W",
      covariates = covariates,
      timeVar = timeVar,
      eventVar = eventVar,
      stratumLabel = label
    )

    if (is.null(res)) {
      cat("    both arms are not represented; skipped\n")
      next
    }

    row <- res$table
    row$benefitGroup <- gName
    row$cutPoint <- cutPoint
    row$timeVariable <- timeVar
    row$eventVariable <- eventVar
    rows[[gName]] <- row

    print(
      row[, c(
        "n", "nGroup0", "nGroup1", "nEvents", "events0", "events1",
        "hrUnadjusted", "hrUnadjustedLower", "hrUnadjustedUpper",
        "pUnadjusted", "logRankP",
        "kmRisk0", "kmRisk1", "riskDifference",
        "riskDifferenceLower", "riskDifferenceUpper"
      )],
      digits = 3, row.names = FALSE
    )

    if (makePlots) {

      annotation <- paste0(
        sprintf(
          "HR %.2f (95%% CI %.2f to %.2f); log-rank P ",
          row$hrUnadjusted, row$hrUnadjustedLower, row$hrUnadjustedUpper
        ),
        formatP(row$logRankP), "\n",
        sprintf(
          "ARD %.2f%% (95%% CI %.2f%% to %.2f%%); P ",
          row$riskDifference, row$riskDifferenceLower,
          row$riskDifferenceUpper
        ),
        formatP(row$riskDifferenceP)
      )

      p <- kmPlot(
        data = groupData,
        exposure = "W",
        timeVar = timeVar,
        eventVar = eventVar,
        title = paste0(panels[[gName]], " ", label),
        legendLabels = armLabels,
        annotation = annotation
      )

      fileName <- paste0(fileNames[[gName]], fileSuffix)
      if (!is.null(plotSubfolder)) {
        fileName <- file.path(plotSubfolder, fileName)
      }
      saveSurvPlot(p, fileName)
      plots[[gName]] <- p
    }

    results[[gName]] <- res
  }

  list(
    cutPoint = cutPoint,
    table = dplyr::bind_rows(rows),
    results = results,
    plots = plots,
    nHigher = sum(work$benefitGroup == "higher"),
    nLower = sum(work$benefitGroup == "lower")
  )
}

# The primary model plus the best model of every RWD population 07
# fitted, so the pre-matching R-/DR-learner stratification of RACING
# is reported alongside the matched one. RACING itself is the same
# trial in both cases; what differs is the tau used to stratify it.
bestByPopulationFile <- file.path(dataFolder, "hte_best_by_population.rds")

bestModels <- if (file.exists(bestByPopulationFile)) {
  readRDS(bestByPopulationFile)
} else {
  bm <- readRDS(file.path(dataFolder, "hte_best.rds"))
  setNames(list(bm), bm$population %||% "matched")
}

primaryModel <- readRDS(file.path(dataFolder, "hte_best.rds"))
primaryPopulation <- primaryModel$population
if (is.null(primaryPopulation)) primaryPopulation <- names(bestModels)[1]

populationOrder <- c(
  intersect(primaryPopulation, names(bestModels)),
  setdiff(names(bestModels), primaryPopulation)
)

armLabels <- config$survivalArmLabels
if (is.null(armLabels)) {
  armLabels <- c("High-intensity statin", "Moderate statin + ezetimibe")
}

# ============================================================
# Population loop
# ============================================================
allSurvival <- list()

for (popName in populationOrder) {

bestModel <- bestModels[[popName]]
isPrimary <- identical(popName, primaryPopulation)

# The contrast goes in every file name, the primary one included --
# same reasoning as 08.calibration.R. `popName` is pairTag() of the
# arm pair, so surv_arm_overall_modEze_vs_highMono.pdf says which two
# arms the curves are, which an unsuffixed surv_arm_overall.pdf did
# not. isPrimary still controls the console output, not the name.
suffix <- paste0("_", popName)

cat("\n============================================================\n")
cat("Survival - population: ", popName,
    if (isPrimary) "  (primary)" else "  (sensitivity)", "\n", sep = "")
cat("  predictor set: ", bestModel$predictorSetName, "\n", sep = "")
cat("  learner      : ", bestModel$learnerName, "\n", sep = "")
cat("  RACING is the same trial in every population; only the tau\n")
cat("  used to stratify it differs.\n")
cat("============================================================\n")

racing <- bestModel$data$racing
racing$tauHat <- bestModel$tau$racing

if (!all(c(timeVar, eventVar) %in% names(racing))) {
  stop(
    "RACING is missing survival columns: ",
    paste(setdiff(c(timeVar, eventVar), names(racing)), collapse = ", ")
  )
}

covariates <- c(
  bestModel$predictorSet$category,
  bestModel$predictorSet$numeric
)

# The primary split, resolved against THIS population's tau. With the
# default quantile mode it is the median of predicted benefit in
# RACING, so the two groups are the same size by construction and the
# within-group randomized comparison gets as many events as the trial
# can give it.
benefitCutSpec <- resolveBenefitCutPoint(racing$tauHat, config)
benefitCut <- benefitCutSpec$value

racing <- racing %>%
  dplyr::mutate(
    W = factor(as.character(.data[[config$treatmentVar]]), levels = c("0", "1")),
    benefitGroup = benefitGroupFactor(tauHat, benefitCut),
    predictedBenefit = dplyr::if_else(benefitGroup == "higher", 1L, 0L),
    concordant = dplyr::if_else(
      (predictedBenefit == 1L & W == "1") |
        (predictedBenefit == 0L & W == "0"),
      1L, 0L
    )
  )

outcomeUnit <- currentOutcomeSpec(config)$unit
cat("Predicted ", currentOutcomeSpec(config)$shortLabel,
    " effect (tau) in RACING: ", sep = "")
cat(sprintf(
  "median %.3f, range %.3f to %.3f %s\n",
  stats::median(racing$tauHat), min(racing$tauHat), max(racing$tauHat),
  outcomeUnit
))
cat("Primary HPB / LPB split: ", benefitCutSpec$label, "\n", sep = "")
cat("  (tau <= ", format(round(benefitCut, 4)), " = higher predicted benefit)\n",
    sep = "")
if (identical(benefitCutSpec$source, "quantile")) {
  cat("  The split is data-driven, so this VALUE is not comparable\n")
  cat("  across settings even though the quantile is. Section 4 below\n")
  cat("  repeats the comparison at the other quantiles.\n")
}

cat("\nPredicted-benefit groups in RACING:\n")
print(table(
  benefitGroup = racing$benefitGroup,
  arm = racing$W
))
cat("\nConcordance of the randomized arm with the prediction:\n")
print(table(concordant = racing$concordant))

# If predicted tau never crosses the cut-point there is only one
# group: the group-specific rows then just repeat the overall result,
# and "concordant" becomes a relabelling of the randomized arm. Say
# so, because the tables below would otherwise look like a real
# subgroup finding.
#
# A quantile split cannot do this -- that is the whole reason it is
# the default -- so the check only has teeth under a fixed cut-point.
# It is still run in quantile mode, because a tau with heavy ties
# could in principle put the median on a spike and leave one side
# nearly empty.
propBenefit <- mean(racing$predictedBenefit)

if (propBenefit >= 0.98 || propBenefit <= 0.02) {
  warning(
    sprintf(
      paste0(
        "Predicted tau is on one side of the %s for %.1f%% of RACING, so ",
        "the HPB / LPB split is degenerate: the group rows repeat the ",
        "overall result and 'concordant' is just the randomized arm ",
        "relabelled. Predicted tau runs from %.3f to %.3f (median %.3f). ",
        "%s"
      ),
      benefitCutSpec$label, 100 * propBenefit,
      min(racing$tauHat), max(racing$tauHat),
      stats::median(racing$tauHat),
      if (identical(benefitCutSpec$source, "quantile")) {
        paste0(
          "The split is already a quantile of tau, so this means tau is ",
          "almost constant in RACING -- the model separates nobody here, ",
          "and no choice of cut-point will fix that."
        )
      } else {
        paste0(
          "Section 4 still splits the trial at tau quantiles, so read ",
          "those and the interaction test; or set ",
          "analysisConfig$benefitCutPointMode to \"quantile\" to make a ",
          "quantile the primary split."
        )
      }
    )
  )
  cat(sprintf(
    "\n*** Degenerate benefit split: %.1f%% on one side of tau = %.3f ***\n",
    100 * max(propBenefit, 1 - propBenefit), benefitCut
  ))
  cat(sprintf(
    "    predicted tau range %.3f to %.3f, median %.3f\n",
    min(racing$tauHat), max(racing$tauHat), stats::median(racing$tauHat)
  ))
}

# ------------------------------------------------------------
# 1. The two randomized arms inside each predicted-benefit group
#
#    Which patients count as higher predicted benefit is a
#    configuration choice (benefitCutPointMode), not something
#    written into the code -- by default the median of predicted
#    benefit in RACING. Within a group the comparison is still the
#    randomized one, which is what makes it interpretable: log-rank,
#    unadjusted and covariate-adjusted Cox, and the Kaplan-Meier
#    absolute risk difference at config$survivalMaxDays.
# ------------------------------------------------------------
survivalResults <- list()
survivalTables <- list()

primaryCut <- analyseBenefitCutPoint(
  data = racing,
  cutPoint = benefitCut,
  covariates = covariates,
  timeVar = timeVar,
  eventVar = eventVar,
  fileSuffix = suffix
)

for (gName in names(primaryCut$results)) {
  res <- primaryCut$results[[gName]]
  res$plot <- primaryCut$plots[[gName]]
  survivalResults[[gName]] <- res
  survivalTables[[gName]] <-
    primaryCut$table[primaryCut$table$benefitGroup == gName, , drop = FALSE]
}

# Overall RACING, so the two group-specific effects can be read
# against the trial result they came from.
cat("\n--- Overall RACING (n = ", nrow(racing), ") ---\n", sep = "")

overallRes <- coxSummary(
  data = racing,
  exposure = "W",
  covariates = covariates,
  timeVar = timeVar,
  eventVar = eventVar,
  stratumLabel = "Overall RACING"
)

if (!is.null(overallRes)) {

  print(
    overallRes$table[, c(
      "n", "nEvents", "hrUnadjusted", "hrUnadjustedLower",
      "hrUnadjustedUpper", "pUnadjusted", "logRankP",
      "kmRisk0", "kmRisk1", "riskDifference"
    )],
    digits = 3, row.names = FALSE
  )

  overallRes$plot <- kmPlot(
    data = racing,
    exposure = "W",
    timeVar = timeVar,
    eventVar = eventVar,
    title = "(C) Overall RACING",
    legendLabels = armLabels,
    annotation = paste0(
      sprintf(
        "HR %.2f (95%% CI %.2f to %.2f); log-rank P ",
        overallRes$table$hrUnadjusted,
        overallRes$table$hrUnadjustedLower,
        overallRes$table$hrUnadjustedUpper
      ),
      formatP(overallRes$table$logRankP), "\n",
      sprintf(
        "ARD %.2f%% (95%% CI %.2f%% to %.2f%%); P ",
        overallRes$table$riskDifference,
        overallRes$table$riskDifferenceLower,
        overallRes$table$riskDifferenceUpper
      ),
      formatP(overallRes$table$riskDifferenceP)
    )
  )
  saveSurvPlot(overallRes$plot, paste0("arm_overall", suffix))

  overallRow <- overallRes$table
  overallRow$benefitGroup <- "overall"
  overallRow$cutPoint <- NA_real_
  overallRow$timeVariable <- timeVar
  overallRow$eventVariable <- eventVar

  survivalResults[["overall"]] <- overallRes
  survivalTables[["overall"]] <- overallRow
}

# The headline table: the arm effect side by side in the two groups.
if (nrow(primaryCut$table) > 0) {
  cat("\n=== Arm effect within each predicted-benefit group ===\n")
  cat("Split: ", benefitCutSpec$label, "\n", sep = "")
  cat("Risk is the Kaplan-Meier cumulative incidence at ",
      config$survivalMaxDays, " days; group 0 = ", armLabels[1],
      ", group 1 = ", armLabels[2], ".\n", sep = "")
  print(
    primaryCut$table %>%
      dplyr::select(
        benefitGroup, stratum, n, nGroup0, nGroup1, nEvents,
        kmRisk0, kmRisk1,
        riskDifference, riskDifferenceLower, riskDifferenceUpper,
        hrUnadjusted, hrUnadjustedLower, hrUnadjustedUpper,
        logRankP, hrAdjusted, pAdjusted
      ) %>%
      as.data.frame(),
    digits = 3, row.names = FALSE
  )
}

# ------------------------------------------------------------
# 2. Concordant vs discordant treatment
# ------------------------------------------------------------
cat("\n--- Concordant vs discordant treatment ---\n")

concordanceRes <- coxSummary(
  data = racing,
  exposure = "concordant",
  covariates = covariates,
  timeVar = timeVar,
  eventVar = eventVar,
  stratumLabel = "Concordant vs discordant"
)

if (!is.null(concordanceRes)) {
  print(concordanceRes$table, digits = 3)
  survivalTables[["concordance"]] <- concordanceRes$table
  survivalResults[["concordance"]] <- concordanceRes

  pConc <- kmPlot(
    data = racing,
    exposure = "concordant",
    timeVar = timeVar,
    eventVar = eventVar,
    title = "Treatment concordant with the predicted benefit",
    legendLabels = c("Discordant", "Concordant"),
    annotation = sprintf(
      "Adjusted HR %.2f (95%% CI %.2f-%.2f)",
      concordanceRes$table$hrAdjusted,
      concordanceRes$table$hrAdjustedLower,
      concordanceRes$table$hrAdjustedUpper
    )
  )
  saveSurvPlot(pConc, paste0("concordance", suffix))
}

# ------------------------------------------------------------
# 3. Interaction: does the arm effect differ between the two groups?
#    This is the test that matters for heterogeneity. The two
#    within-group hazard ratios from section 1 can look very
#    different and still be one effect seen twice; only this test
#    speaks to whether they really differ.
# ------------------------------------------------------------
cat("\n--- Treatment-by-predicted-benefit interaction ---\n")

interactionTests <- list()

# (a) The binary HPB / LPB grouping of section 1.
#     Only estimable when both groups exist and carry events.
groupEvents <- tapply(
  racing[[eventVar]], racing$benefitGroup, function(x) sum(x == 1)
)
groupEvents <- groupEvents[!is.na(groupEvents)]

if (length(groupEvents) == 2 && all(groupEvents >= 5)) {

  mainModel <- survival::coxph(
    survFormula(timeVar, eventVar, "W + benefitGroup"),
    data = racing
  )
  interModel <- survival::coxph(
    survFormula(timeVar, eventVar, "W * benefitGroup"),
    data = racing
  )

  lrtBinary <- stats::anova(mainModel, interModel)
  print(summary(interModel)$coefficients, digits = 3)
  cat("Likelihood-ratio p for W x predicted-benefit group: ",
      signif(lrtPValue(lrtBinary), 3), "\n", sep = "")

  interactionTests$binary <- data.frame(
    term = "W x predictedBenefitGroup",
    lrtP = lrtPValue(lrtBinary)
  )

} else {
  cat(
    "Skipped: the binary HPB / LPB split is degenerate ",
    "(events per group: ",
    paste(
      paste0(names(groupEvents), " ", groupEvents), collapse = ", "
    ),
    "). The continuous test below is the one to read.\n",
    sep = ""
  )
  interactionTests$binary <- data.frame(
    term = "W x predictedBenefitGroup",
    lrtP = NA_real_
  )
}

# (b) Continuous predicted benefit, which keeps all the information
racing$tauHatScaled <- as.numeric(scale(racing$tauHat))

mainModelC <- survival::coxph(
  survFormula(timeVar, eventVar, "W + tauHatScaled"),
  data = racing
)
interModelC <- survival::coxph(
  survFormula(timeVar, eventVar, "W * tauHatScaled"),
  data = racing
)

lrtContinuous <- stats::anova(mainModelC, interModelC)
print(summary(interModelC)$coefficients, digits = 3)
cat("Likelihood-ratio p for W x continuous predicted benefit: ",
    signif(lrtPValue(lrtContinuous), 3), "\n", sep = "")

interactionTests$continuous <- data.frame(
  term = "W x tauHat (per SD)",
  lrtP = lrtPValue(lrtContinuous)
)

interactionTable <- dplyr::bind_rows(interactionTests)
interactionTable$population <- popName

# ------------------------------------------------------------
# 4. Sensitivity over the benefit cut-point
#
#    Exactly the analysis of section 1, repeated at the other
#    cut-points named in the configuration: the remaining quantiles
#    of predicted tau in benefitCutPointQuantiles, plus any fixed
#    values in benefitCutPointsExtra.
#
#    With the default quantile mode the primary split is the median,
#    so this panel is Q1 and Q3 -- a pre-specified sweep across the
#    predicted-benefit distribution rather than a single threshold
#    nobody can justify in advance. The primary is dropped from the
#    list below so it is not run twice.
#
#    Read these together, not as three chances at a positive result.
#    They are three nested splits of one trial on one tau, so they
#    are heavily correlated; the interaction test in section 3 is the
#    single test that speaks to whether the arm effect really varies
#    with predicted benefit.
# ------------------------------------------------------------
cat("\n--- Cut-point sensitivity ---\n")

extraCuts <- currentBenefitCutPointsExtra(config)
quantileProbs <- as.numeric(config$benefitCutPointQuantiles)

quantileCuts <- if (length(quantileProbs) > 0) {
  stats::quantile(
    racing$tauHat, probs = quantileProbs, names = FALSE, na.rm = TRUE
  )
} else {
  numeric(0)
}

if (length(quantileCuts) > 0) {
  cat("Quantiles of predicted tau used as cut-points:\n")
  print(round(
    stats::setNames(quantileCuts, paste0(100 * quantileProbs, "%")), 3
  ))
}

# Rounded to the precision cutPointTag() uses, so the cut-point named
# in the table and the cut-point in the file name are one number.
sensitivityCuts <- setdiff(
  unique(round(c(extraCuts, quantileCuts), 3)),
  round(benefitCut, 3)
)

sensitivityRows <- list(primaryCut$table)

for (cp in sensitivityCuts) {

  res <- analyseBenefitCutPoint(
    data = racing,
    cutPoint = cp,
    covariates = covariates,
    timeVar = timeVar,
    eventVar = eventVar,
    fileSuffix = paste0("_", cutPointTag(cp), suffix),
    plotSubfolder = "survival",
    makePlots = isTRUE(config$survivalPlotAllCutPoints)
  )

  if (nrow(res$table) > 0) {
    sensitivityRows[[length(sensitivityRows) + 1]] <- res$table
  }
}

sensitivityTable <- dplyr::bind_rows(sensitivityRows)

if (nrow(sensitivityTable) > 0) {
  cat("\n=== HPB vs LPB across cut-points ===\n")
  print(
    sensitivityTable %>%
      dplyr::select(
        cutPoint, benefitGroup, n, nEvents,
        kmRisk0, kmRisk1, riskDifference,
        hrUnadjusted, hrUnadjustedLower, hrUnadjustedUpper, logRankP
      ) %>%
      as.data.frame(),
    digits = 3, row.names = FALSE
  )
  sensitivityTable$population <- popName
}

# ------------------------------------------------------------
# 5. Secondary time-to-event outcomes, benefit group x arm
# ------------------------------------------------------------
secondaryPairs <- list(
  c("primaryEvent", "primaryEventDays"),
  c("allDeath", "allDeathDays"),
  c("cvDeath", "cvDeathDays"),
  c("mi", "miDays"),
  c("revasc", "revascDays"),
  c("stroke", "strokeDays")
)

secondaryRows <- list()

for (pair in secondaryPairs) {

  if (!all(pair %in% names(racing))) next
  if (sum(racing[[pair[1]]] == 1, na.rm = TRUE) < 15) next

  for (sName in c("higher", "lower", "overall")) {

    dat <- switch(
      sName,
      higher = racing %>% dplyr::filter(benefitGroup == "higher"),
      lower = racing %>% dplyr::filter(benefitGroup == "lower"),
      overall = racing
    )

    if (nrow(dat) < (config$survivalMinGroupSize %||% 50)) next

    res <- try(
      coxSummary(
        data = dat,
        exposure = "W",
        covariates = covariates,
        timeVar = pair[2],
        eventVar = pair[1],
        stratumLabel = sName
      ),
      silent = TRUE
    )

    if (inherits(res, "try-error") || is.null(res)) next

    row <- res$table
    row$outcome <- pair[1]
    row$benefitGroup <- sName
    row$cutPoint <- benefitCut
    secondaryRows[[length(secondaryRows) + 1]] <- row
  }
}

secondaryTable <- dplyr::bind_rows(secondaryRows)

if (nrow(secondaryTable) > 0) {
  cat("\n--- Secondary outcomes ---\n")
  print(
    secondaryTable %>%
      dplyr::select(
        outcome, benefitGroup, n, nEvents,
        hrUnadjusted, hrUnadjustedLower, hrUnadjustedUpper, pUnadjusted
      ) %>%
      as.data.frame(),
    digits = 3, row.names = FALSE
  )
  secondaryTable$population <- popName
}

# ------------------------------------------------------------
# 6. Subgroups by ACHIEVED 1-year LDL
#
#    The whole of section 1 and section 2 again, restricted to
#    participants whose 1-year LDL stayed at or above each threshold
#    in analysisConfig$survivalLdlSubgroups -- the patients who did
#    not reach the guideline target, and for whom the treatment
#    decision is therefore still live.
#
#    THIS IS EXPLORATORY, and not for the usual subgroup reasons.
#    1-year LDL is measured AFTER randomisation. Conditioning on it
#    does not slice the randomised comparison, it breaks it:
#    moderate + ezetimibe lowers LDL more, so a participant who is
#    still above 70 ON THAT ARM is a worse responder than one still
#    above 70 on high-intensity monotherapy. The two arms inside the
#    subgroup are no longer exchangeable, and the arm contrast there
#    carries whatever made the LDL stay high -- adherence, a higher
#    starting point, something unmeasured.
#
#    So these tables answer "among patients who did not reach target,
#    what happened", which is a descriptive question. They do not
#    answer "does the treatment work better in patients who do not
#    reach target", and the adjusted Cox does not fix that.
#
#    The HPB / LPB split is INHERITED from the full population, not
#    recomputed inside the subgroup. The labels have to mean the same
#    thing as in section 1 -- a patient's predicted benefit does not
#    change because other patients were removed -- and a median taken
#    inside the subgroup would silently relabel people.
# ------------------------------------------------------------
ldlSubgroupTable <- NULL
ldlThresholds <- as.numeric(config$survivalLdlSubgroups)

if (length(ldlThresholds) > 0 && "ldlAt1Year" %in% names(racing)) {

  cat("\n--- Subgroups by achieved 1-year LDL ---\n")
  cat("Post-randomisation conditioning: read as descriptive.\n")

  subgroupRows <- list()

  for (threshold in sort(ldlThresholds, decreasing = TRUE)) {

    sub <- racing[
      !is.na(racing$ldlAt1Year) & racing$ldlAt1Year >= threshold, ,
      drop = FALSE
    ]

    cat(sprintf(
      "\n  1-year LDL >= %g mg/dL: %d of %d participants (%.1f%%)\n",
      threshold, nrow(sub), nrow(racing), 100 * nrow(sub) / nrow(racing)
    ))

    if (nrow(sub) < (config$survivalMinGroupSize %||% 50)) {
      cat("    fewer than ", config$survivalMinGroupSize %||% 50,
          " participants; skipped\n", sep = "")
      next
    }

    # How the arms split inside the subgroup. A lopsided table here
    # IS the selection effect described above, so it is printed
    # rather than left for the reader to infer from the n.
    cat("    arm x benefit group inside the subgroup:\n")
    print(table(benefitGroup = sub$benefitGroup, arm = sub$W))

    tag <- paste0("ldl_ge_", threshold)

    # Section 1 again: arms within each predicted-benefit group.
    cut <- analyseBenefitCutPoint(
      data = sub,
      cutPoint = benefitCut,
      covariates = covariates,
      timeVar = timeVar,
      eventVar = eventVar,
      fileSuffix = paste0("_", tag, suffix),
      plotSubfolder = "ldl_subgroup",
      makePlots = TRUE
    )

    if (nrow(cut$table) > 0) {
      r <- cut$table
      r$subgroup <- tag
      r$ldlThreshold <- threshold
      r$nSubgroup <- nrow(sub)
      r$exposureLabel <- "arm within predicted-benefit group"
      subgroupRows[[length(subgroupRows) + 1]] <- r
    }

    # Overall arm effect in the subgroup, and concordance.
    for (exposureVar in c("W", "concordant")) {

      res <- try(
        coxSummary(
          data = sub,
          exposure = exposureVar,
          covariates = covariates,
          timeVar = timeVar,
          eventVar = eventVar,
          stratumLabel = paste0(
            if (identical(exposureVar, "W")) "Arm" else "Concordance",
            ", 1-year LDL >= ", threshold
          )
        ),
        silent = TRUE
      )

      if (inherits(res, "try-error") || is.null(res)) next

      r <- res$table
      r$benefitGroup <- if (identical(exposureVar, "W")) {
        "overall"
      } else {
        "concordance"
      }
      r$cutPoint <- benefitCut
      r$timeVariable <- timeVar
      r$eventVariable <- eventVar
      r$subgroup <- tag
      r$ldlThreshold <- threshold
      r$nSubgroup <- nrow(sub)
      r$exposureLabel <- if (identical(exposureVar, "W")) {
        "arm, whole subgroup"
      } else {
        "concordant vs discordant, whole subgroup"
      }
      subgroupRows[[length(subgroupRows) + 1]] <- r

      if (identical(exposureVar, "concordant")) {
        pSub <- kmPlot(
          data = sub,
          exposure = "concordant",
          timeVar = timeVar,
          eventVar = eventVar,
          title = paste0(
            "Concordant vs discordant, 1-year LDL >= ", threshold, " mg/dL"
          ),
          legendLabels = c("Discordant", "Concordant"),
          annotation = "Post-randomisation subgroup: descriptive only"
        )
        saveSurvPlot(
          pSub, file.path("ldl_subgroup", paste0("concordance_", tag, suffix))
        )
      }
    }
  }

  if (length(subgroupRows) > 0) {
    ldlSubgroupTable <- dplyr::bind_rows(subgroupRows)
    ldlSubgroupTable$population <- popName
    ldlSubgroupTable$setting <- currentSetting
    ldlSubgroupTable$postRandomisationSubgroup <- TRUE

    cat("\n=== Survival by achieved 1-year LDL (exploratory) ===\n")
    print(
      ldlSubgroupTable %>%
        dplyr::select(
          ldlThreshold, nSubgroup, exposureLabel, benefitGroup,
          n, nEvents, kmRisk0, kmRisk1, riskDifference,
          hrUnadjusted, hrUnadjustedLower, hrUnadjustedUpper, logRankP
        ) %>%
        as.data.frame(),
      digits = 3, row.names = FALSE
    )
  }

} else if (length(ldlThresholds) > 0) {
  message(
    "survivalLdlSubgroups is set but RACING has no ldlAt1Year column; ",
    "the achieved-LDL subgroups are skipped."
  )
}

survivalTable <- dplyr::bind_rows(survivalTables)
survivalTable$population <- popName
survivalTable$predictorSet <- bestModel$predictorSetName
survivalTable$learner <- bestModel$learnerName

# Where the split came from, in the table itself. With a quantile
# split the cut-point VALUE differs between settings even though the
# quantile does not, so survival_main.csv has to carry both or a row
# read on its own cannot say what "higher predicted benefit" meant.
survivalTable$cutPointSource <- benefitCutSpec$source
survivalTable$cutPointQuantile <- benefitCutSpec$quantile
survivalTable$cutPointValue <- benefitCut
survivalTable$outcomeVar <- config$outcomeVar
survivalTable$setting <- currentSetting

cat("\n=== Survival summary: ", popName, " population ===\n", sep = "")
print(
  survivalTable %>%
    dplyr::select(
      stratum, exposure, n, nEvents, eventsPerParameter,
      hrUnadjusted, hrUnadjustedLower, hrUnadjustedUpper,
      hrAdjusted, hrAdjustedLower, hrAdjustedUpper,
      kmRisk0, kmRisk1, riskDifference,
      riskDifferenceLower, riskDifferenceUpper
    ) %>%
    as.data.frame(),
  digits = 3, row.names = FALSE
)

allSurvival[[popName]] <- list(
  population = popName,
  predictorSet = bestModel$predictorSetName,
  learner = bestModel$learnerName,
  results = survivalResults,
  mainTable = survivalTable,
  interaction = interactionTable,
  sensitivity = sensitivityTable,
  secondary = secondaryTable,
  ldlSubgroup = ldlSubgroupTable,
  racing = racing
)

}   # end of the population loop

# ============================================================
# Combined output across populations
# ============================================================
bindAcross <- function(field) {
  parts <- lapply(allSurvival, function(x) x[[field]])
  parts <- parts[!vapply(parts, is.null, logical(1))]
  parts <- parts[vapply(parts, function(p) nrow(p) > 0, logical(1))]
  if (length(parts) == 0) return(NULL)
  dplyr::bind_rows(parts)
}

mainAll <- bindAcross("mainTable")
if (!is.null(mainAll)) saveTable(mainAll, "survival_main")

interactionAll <- bindAcross("interaction")
if (!is.null(interactionAll)) {
  saveTable(interactionAll, "survival_interaction_tests")
  cat("\n=== Treatment-by-predicted-benefit interaction, all populations ===\n")
  print(as.data.frame(interactionAll), digits = 3, row.names = FALSE)
}

sensitivityAll <- bindAcross("sensitivity")
if (!is.null(sensitivityAll)) {
  saveTable(sensitivityAll, "survival_cutpoint_sensitivity")
}

secondaryAll <- bindAcross("secondary")
if (!is.null(secondaryAll)) {
  saveTable(secondaryAll, "survival_secondary_outcomes")
}

# Exploratory, and labelled as such in the file itself: every row
# carries postRandomisationSubgroup = TRUE, because a CSV read months
# later will not come with the caveat attached.
ldlSubgroupAll <- bindAcross("ldlSubgroup")
if (!is.null(ldlSubgroupAll)) {
  saveTable(ldlSubgroupAll, "survival_by_achieved_ldl")
}

# Arm effect in the predicted-benefit groups, populations side by side.
if (!is.null(mainAll) && length(allSurvival) > 1) {
  cat("\n=== Predicted-benefit groups across populations ===\n")
  print(
    mainAll %>%
      dplyr::filter(exposure == "W") %>%
      dplyr::select(
        population, predictorSet, learner, benefitGroup, n, nEvents,
        kmRisk0, kmRisk1, riskDifference,
        hrUnadjusted, hrUnadjustedLower, hrUnadjustedUpper
      ) %>%
      as.data.frame(),
    digits = 3, row.names = FALSE
  )
}

saveRDS(allSurvival, file.path(dataFolder, "hte_survival.rds"))

message("Survival analysis done.")
