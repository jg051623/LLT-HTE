processLdlOutcome <- function(
    dataFolder,
    inputFile = file.path(dataFolder, "ldlOutcome.rds"),
    settingsFile = file.path("inst", "settings", "outcome.csv"),
    onTreatmentFile = file.path(dataFolder, "ldlOutcome_1year_on_treatment.rds"),
    ittFile = file.path(dataFolder, "ldlOutcome_1year_itt.rds"),
    minMonths = 3,
    maxMonths = 15,
    targetMonths = 12,
    verbose = TRUE) {
  
  outcomeSpecs <- read.csv(
    settingsFile,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  ldlSpec <- outcomeSpecs %>%
    dplyr::filter(
      tolower(outcome_name) %in% c(
        "ldlat1year",
        "ldl_at_1_year",
        "ldl1year"
      )
    )
  
  if (nrow(ldlSpec) == 0) {
    stop("LDL outcome definition was not found in outcome.csv")
  }
  
  plausibleLower <- if (
    "plausible_lower" %in% names(ldlSpec)
  ) {
    suppressWarnings(
      as.numeric(ldlSpec$plausible_lower[1])
    )
  } else {
    NA_real_
  }
  
  plausibleUpper <- if (
    "plausible_upper" %in% names(ldlSpec)
  ) {
    suppressWarnings(
      as.numeric(ldlSpec$plausible_upper[1])
    )
  } else {
    NA_real_
  }
  
  outcome <- readRDS(inputFile)
  
  requiredColumns <- c(
    "cohortDefinitionId",
    "subjectId",
    "cohortStartDate",
    "cohortEndDate",
    "measurementId",
    "measurementDate",
    "valueAsNumber"
  )
  
  missingColumns <- setdiff(
    requiredColumns,
    names(outcome)
  )
  
  if (length(missingColumns) > 0) {
    stop(
      paste(
        "LDL outcome is missing:",
        paste(missingColumns, collapse = ", ")
      )
    )
  }
  
  outcome <- outcome %>%
    dplyr::mutate(
      cohortStartDate = as.Date(cohortStartDate),
      cohortEndDate = as.Date(cohortEndDate),
      measurementDate = as.Date(measurementDate)
    ) %>%
    dplyr::filter(
      !is.na(valueAsNumber),
      is.finite(valueAsNumber),
      valueAsNumber > 0,
      !is.na(cohortStartDate),
      !is.na(measurementDate)
    )
  
  nAfterBasicCleaning <- nrow(outcome)
  
  # ------------------------------------------------------------
  # Common 3-15 month follow-up window
  #
  # Applied first so the plausible range and the dominant unit are
  # both decided from measurements inside the outcome window, rather
  # than from the patient's whole measurement history.
  # ------------------------------------------------------------
  outcome <- outcome %>%
    dplyr::mutate(
      windowStartDate =
        cohortStartDate %m+%
        lubridate::period(months = minMonths),
      
      windowEndDate =
        cohortStartDate %m+%
        lubridate::period(months = maxMonths),
      
      targetDate =
        cohortStartDate %m+%
        lubridate::period(months = targetMonths)
    ) %>%
    dplyr::filter(
      measurementDate >= windowStartDate,
      measurementDate <= windowEndDate
    )
  
  nInWindow <- nrow(outcome)
  
  # ------------------------------------------------------------
  # Plausible LDL range
  #
  # Before the unit step: the ranges in outcome.csv / features.csv are
  # mg/dL, so this removes values recorded in mmol/L. In the reverse
  # order, if the most frequent unit concept happened to be the
  # non-conventional one, the range filter then discarded almost
  # every row that survived.
  # ------------------------------------------------------------
  if (!is.na(plausibleLower)) {
    outcome <- outcome %>%
      dplyr::filter(
        valueAsNumber >= plausibleLower
      )
  }
  
  if (!is.na(plausibleUpper)) {
    outcome <- outcome %>%
      dplyr::filter(
        valueAsNumber <= plausibleUpper
      )
  }
  
  nAfterPlausibleRange <- nrow(outcome)
  
  # ------------------------------------------------------------
  # Dominant LDL unit only
  # ------------------------------------------------------------
  if ("unitConceptId" %in% names(outcome)) {
    
    outcome <- outcome %>%
      dplyr::mutate(
        .unitKey = dplyr::if_else(
          is.na(unitConceptId),
          "__NA__",
          as.character(unitConceptId)
        )
      )
    
    unitCounts <- outcome %>%
      dplyr::count(
        .unitKey,
        name = "n"
      ) %>%
      dplyr::arrange(
        dplyr::desc(n),
        .unitKey
      )
    
    dominantUnit <- unitCounts$.unitKey[1]
    
    outcome <- outcome %>%
      dplyr::filter(
        .unitKey == dominantUnit
      )
    
  } else {
    
    dominantUnit <- "NO_UNIT_COLUMN"
    outcome$.unitKey <- dominantUnit
  }
  
  nAfterDominantUnit <- nrow(outcome)
  
  if (verbose) {
    message(sprintf(
      "LDL outcome rows: clean %d -> window %d -> range %d -> unit %d",
      nAfterBasicCleaning, nInWindow,
      nAfterPlausibleRange, nAfterDominantUnit
    ))
  }
  
  # ------------------------------------------------------------
  # Helper: same-day mean + closest to 12 months
  # ------------------------------------------------------------
  selectClosestLdl <- function(data, estimandName) {
    
    sameDay <- data %>%
      dplyr::group_by(
        cohortDefinitionId,
        subjectId,
        cohortStartDate,
        cohortEndDate,
        measurementDate,
        targetDate
      ) %>%
      dplyr::summarise(
        valueAsNumber = mean(
          valueAsNumber,
          na.rm = TRUE
        ),
        nMeasurementsSameDay =
          dplyr::n(),
        .groups = "drop"
      )
    
    sameDay %>%
      dplyr::mutate(
        daysFromTarget =
          abs(
            as.integer(
              measurementDate -
                targetDate
            )
          ),
        
        daysAfterIndex =
          as.integer(
            measurementDate -
              cohortStartDate
          ),
        
        daysBeforeTreatmentEnd =
          as.integer(
            cohortEndDate -
              measurementDate
          )
      ) %>%
      dplyr::arrange(
        cohortDefinitionId,
        subjectId,
        cohortStartDate,
        daysFromTarget,
        measurementDate
      ) %>%
      dplyr::group_by(
        cohortDefinitionId,
        subjectId,
        cohortStartDate
      ) %>%
      dplyr::slice_head(
        n = 1
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        outcomeName = "ldlAt1Year",
        estimand = estimandName,
        dominantUnit = dominantUnit
      ) %>%
      dplyr::select(
        cohortDefinitionId,
        subjectId,
        cohortStartDate,
        cohortEndDate,
        outcomeName,
        estimand,
        measurementDate,
        valueAsNumber,
        dominantUnit,
        nMeasurementsSameDay,
        daysAfterIndex,
        daysFromTarget,
        daysBeforeTreatmentEnd
      )
  }
  
  # ============================================================
  # 1. ON-TREATMENT
  # LDL measurement must occur while treatment is ongoing.
  # ============================================================
  onTreatmentCandidates <- outcome %>%
    dplyr::filter(
      !is.na(cohortEndDate),
      measurementDate <= cohortEndDate
    )
  
  onTreatment <- selectClosestLdl(
    data = onTreatmentCandidates,
    estimandName = "on_treatment"
  )
  
  # ============================================================
  # 2. ITT
  # Ignore cohortEndDate; use any LDL in the 3-15 month window.
  # ============================================================
  itt <- selectClosestLdl(
    data = outcome,
    estimandName = "itt"
  )
  
  if (verbose) {
    message(
      paste(
        "On-treatment LDL outcome episodes:",
        nrow(onTreatment)
      )
    )
    
    message(
      paste(
        "ITT LDL outcome episodes:",
        nrow(itt)
      )
    )
  }
  
  saveRDS(
    onTreatment,
    onTreatmentFile
  )
  
  saveRDS(
    itt,
    ittFile
  )
  
  invisible(
    list(
      onTreatment = onTreatment,
      itt = itt
    )
  )
}


# Example:
#
# library(dplyr)
# library(lubridate)
#
# processLdlOutcome(
#   dataFolder = "./Data_260304"
# )
