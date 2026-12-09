#' Check what CreateLabBaseline.sql promised, and report it.
#'
#' 261208 moved the baseline-lab selection into SQL
#' (inst/sql/CreateLabBaseline.sql), because shipping a whole
#' measurement window to R and discarding all but one value per
#' episode was the slow step of the extraction. What used to be
#' processBaselineLabs() in R/selectBaselineLabs.R is therefore gone.
#'
#' Pushing work into SQL moves it somewhere it cannot be read at a
#' glance, so this function exists to hold the SQL to its contract
#' rather than to trust it:
#'
#'   - exactly one row per episode per lab
#'   - every value inside the plausible range from features.csv
#'   - exactly one unit concept per lab
#'   - every measurement on or before index and inside the window
#'
#' A violation is an error, not a warning. Each of these is something
#' the SQL is supposed to make impossible, so if one appears the
#' selection logic is wrong and the model downstream would be built on
#' it silently.
#'
#' It also writes the two CSVs the old function wrote, from the funnel
#' and unit tables the SQL filled in:
#'
#'   labCleaningSummary.csv   how many measurements each step removed
#'   labUnitSummary.csv       every unit seen, and which one won
#'
#' @param dataFolder     where createFeatures() wrote baseline_labs/
#' @param settingsFile   features.csv, for the declared ranges
#' @param labWindowDays  the window createFeatures() was run with
verifyBaselineLabs <- function(
    dataFolder,
    settingsFile = file.path("inst", "settings", "features.csv"),
    outputFolder = file.path(dataFolder, "baseline_labs"),
    labWindowDays = 365,
    verbose = TRUE) {

  baselineFile <- file.path(outputFolder, "baselineLabs.rds")
  funnelFile <- file.path(outputFolder, "labFunnel.rds")
  unitsFile <- file.path(outputFolder, "labUnits.rds")

  for (f in c(baselineFile, funnelFile, unitsFile)) {
    if (!file.exists(f)) {
      stop(
        "Not found: ", f,
        "\nRun createFeatures() first -- it writes the baseline labs now."
      )
    }
  }

  baselineLabs <- readRDS(baselineFile)
  labFunnel <- readRDS(funnelFile)
  labUnits <- readRDS(unitsFile)

  featureSpecs <- read.csv(
    settingsFile, stringsAsFactors = FALSE, check.names = FALSE
  )

  labSpecs <- featureSpecs %>%
    dplyr::filter(tolower(type) == "lab") %>%
    dplyr::distinct(
      covariate_id, covariate_name, plausible_lower, plausible_upper
    )

  if (nrow(baselineLabs) == 0) {
    stop(
      "baselineLabs.rds is empty. No lab measurement survived the ",
      "window, the plausible range and the dominant-unit filter in ",
      "CreateLabBaseline.sql. labCleaningSummary.csv says which step ",
      "emptied it."
    )
  }

  episodeKey <- c("cohortDefinitionId", "subjectId", "cohortStartDate")
  required <- c(episodeKey, "covariateName", "valueAsNumber",
                "measurementDate", "daysBeforeIndex")
  absent <- setdiff(required, names(baselineLabs))
  if (length(absent) > 0) {
    stop(
      "baselineLabs is missing: ", paste(absent, collapse = ", "),
      ". mergeFeatures() pivots on covariateName and valueAsNumber."
    )
  }

  # ---- one row per episode per lab ---------------------------
  dupes <- baselineLabs %>%
    dplyr::count(
      dplyr::across(dplyr::all_of(c(episodeKey, "covariateName"))),
      name = "n"
    ) %>%
    dplyr::filter(n > 1)

  if (nrow(dupes) > 0) {
    stop(
      nrow(dupes), " episode(s) have more than one baseline value for ",
      "the same lab. CreateLabBaseline.sql takes ROW_NUMBER() = 1 per ",
      "episode, so this cannot happen unless its PARTITION BY no ",
      "longer matches the episode key (",
      paste(episodeKey, collapse = " + "), ")."
    )
  }

  # ---- inside the declared range -----------------------------
  rangeProblems <- character(0)

  for (i in seq_len(nrow(labSpecs))) {
    nm <- labSpecs$covariate_name[i]
    lower <- suppressWarnings(as.numeric(labSpecs$plausible_lower[i]))
    upper <- suppressWarnings(as.numeric(labSpecs$plausible_upper[i]))
    v <- baselineLabs$valueAsNumber[baselineLabs$covariateName == nm]

    if (length(v) == 0) next

    nBad <- sum(
      is.na(v) |
        (!is.na(lower) & v < lower) |
        (!is.na(upper) & v > upper)
    )
    if (nBad > 0) {
      rangeProblems <- c(rangeProblems, sprintf(
        "%s: %d value(s) outside [%s, %s]",
        nm, nBad,
        if (is.na(lower)) "-Inf" else format(lower),
        if (is.na(upper)) "Inf" else format(upper)
      ))
    }
  }

  if (length(rangeProblems) > 0) {
    stop(
      "Baseline lab values outside the plausible range in ",
      settingsFile, ":\n  ",
      paste(rangeProblems, collapse = "\n  "),
      "\nCreateLabBaseline.sql filters on these bounds, so the bounds ",
      "it was rendered with must differ from the ones read here -- ",
      "features.csv changed between the extraction and now."
    )
  }

  # ---- one unit per lab --------------------------------------
  multiUnit <- labUnits %>%
    dplyr::filter(isDominant == 1) %>%
    dplyr::count(covariateName, name = "nDominant") %>%
    dplyr::filter(nDominant > 1)

  if (nrow(multiUnit) > 0) {
    stop(
      "More than one unit is flagged dominant for: ",
      paste(multiUnit$covariateName, collapse = ", "),
      ". The TOP (1) ... ORDER BY n DESC, unit_key ASC in ",
      "CreateLabBaseline.sql is supposed to make that choice unique."
    )
  }

  # ---- window and direction ----------------------------------
  if (any(baselineLabs$daysBeforeIndex < 0, na.rm = TRUE)) {
    stop(
      "Some baseline measurements are dated AFTER the index date. ",
      "CreateLabBaseline.sql requires measurement_date <= ",
      "cohort_start_date."
    )
  }

  tooOld <- sum(baselineLabs$daysBeforeIndex > labWindowDays, na.rm = TRUE)
  if (tooOld > 0) {
    stop(
      tooOld, " baseline measurement(s) are more than ", labWindowDays,
      " days before index. Either createFeatures() ran with a wider ",
      "labWindowDays than the ", labWindowDays, " passed here, or the ",
      "window predicate changed."
    )
  }

  # ---- report ------------------------------------------------
  cleaningSummary <- labFunnel %>%
    dplyr::transmute(
      covariateId,
      labName = covariateName,
      windowDays,
      plausibleLower,
      plausibleUpper,
      dominantUnitConceptId,
      nInWindow,
      nInRange,
      nInDominantUnit,
      nEpisodeDays,
      nBaselineEpisodes = nEpisodes,
      pctRemovedByRange = ifelse(
        nInWindow > 0, 100 * (nInWindow - nInRange) / nInWindow, NA_real_
      ),
      pctRemovedByUnit = ifelse(
        nInRange > 0, 100 * (nInRange - nInDominantUnit) / nInRange, NA_real_
      )
    )

  write.csv(
    cleaningSummary,
    file.path(outputFolder, "labCleaningSummary.csv"),
    row.names = FALSE
  )

  write.csv(
    labUnits,
    file.path(outputFolder, "labUnitSummary.csv"),
    row.names = FALSE
  )

  if (verbose) {
    message(
      "Baseline labs verified: ", nrow(baselineLabs),
      " episode-lab rows, one per episode per lab, all inside the ",
      "declared range and the ", labWindowDays, "-day window."
    )
    cat("\nLab cleaning summary (every step done in SQL):\n")
    print(
      as.data.frame(cleaningSummary[, c(
        "labName", "windowDays", "nInWindow", "nInRange",
        "nInDominantUnit", "nBaselineEpisodes",
        "pctRemovedByRange", "pctRemovedByUnit"
      )]),
      digits = 3, row.names = FALSE
    )

    # A lab that lost most of its rows to the unit filter is the
    # failure mode worth looking at: it usually means the cohort
    # records that lab in two unit systems and the conventional one is
    # not the more common.
    risky <- cleaningSummary$labName[
      !is.na(cleaningSummary$pctRemovedByUnit) &
        cleaningSummary$pctRemovedByUnit > 20
    ]
    if (length(risky) > 0) {
      warning(
        "The dominant-unit filter removed more than 20 percent of ",
        "in-range measurements for: ", paste(risky, collapse = ", "),
        ". Check labUnitSummary.csv -- if a second unit is nearly as ",
        "common, those patients are being dropped rather than ",
        "converted."
      )
    }
  }

  invisible(
    list(
      baselineLabs = baselineLabs,
      cleaning = cleaningSummary,
      units = labUnits
    )
  )
}
