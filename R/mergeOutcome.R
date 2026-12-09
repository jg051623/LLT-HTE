mergeOutcome <- function(
    featureCohort,
    dataFolder,
    onTreatmentFile = file.path(
      dataFolder,
      "ldlOutcome_1year_on_treatment.rds"
    ),
    ittFile = file.path(
      dataFolder,
      "ldlOutcome_1year_itt.rds"
    ),
    onTreatmentOutput = file.path(
      dataFolder,
      "analysis_cohort_on_treatment.rds"
    ),
    ittOutput = file.path(
      dataFolder,
      "analysis_cohort_itt.rds"
    )) {

  episodeKey <- c(
    "cohortDefinitionId",
    "subjectId",
    "cohortStartDate"
  )

  featureCohort <- featureCohort %>%
    dplyr::mutate(
      cohortStartDate = as.Date(cohortStartDate)
    )

  mergeOneOutcome <- function(
      cohort,
      outcomeFile,
      estimandName) {

    if (!file.exists(outcomeFile)) {
      stop(
        paste(
          "Outcome file not found:",
          outcomeFile
        )
      )
    }

    outcome <- readRDS(outcomeFile) %>%
      dplyr::mutate(
        cohortStartDate = as.Date(cohortStartDate)
      )

    requiredColumns <- c(
      episodeKey,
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
          estimandName,
          "outcome is missing:",
          paste(
            missingColumns,
            collapse = ", "
          )
        )
      )
    }

    # Outcome preprocessing should already guarantee
    # one LDL outcome per episode.
    duplicates <- outcome %>%
      dplyr::count(
        dplyr::across(
          dplyr::all_of(episodeKey)
        ),
        name = "n"
      ) %>%
      dplyr::filter(
        n > 1
      )

    if (nrow(duplicates) > 0) {
      stop(
        paste0(
          estimandName,
          ": duplicate outcome records found for the same ",
          "cohortDefinitionId + subjectId + cohortStartDate."
        )
      )
    }

    outcomeForMerge <- outcome %>%
      dplyr::transmute(
        cohortDefinitionId,
        subjectId,
        cohortStartDate,

        ldlAt1Year = valueAsNumber,

        ldlAt1YearMeasurementDate =
          measurementDate,

        ldlAt1YearDaysAfterIndex =
          daysAfterIndex,

        ldlAt1YearDaysFromTarget =
          daysFromTarget,

        ldlAt1YearNMeasurementsSameDay =
          nMeasurementsSameDay
      )

    # LEFT JOIN intentionally keeps all eligible feature episodes.
    # Episodes without an observed 12-month LDL remain NA.
    cohort %>%
      dplyr::left_join(
        outcomeForMerge,
        by = episodeKey
      )
  }

  onTreatmentCohort <- mergeOneOutcome(
    cohort = featureCohort,
    outcomeFile = onTreatmentFile,
    estimandName = "on-treatment"
  )

  ittCohort <- mergeOneOutcome(
    cohort = featureCohort,
    outcomeFile = ittFile,
    estimandName = "ITT"
  )

  saveRDS(
    onTreatmentCohort,
    onTreatmentOutput
  )

  saveRDS(
    ittCohort,
    ittOutput
  )

  invisible(
    list(
      onTreatment = onTreatmentCohort,
      itt = ittCohort
    )
  )
}
