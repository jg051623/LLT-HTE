mergeFeatures <- function(
    eligibleCohort,
    features,
    dataFolder,
    settingsFile = file.path("inst", "settings", "features.csv"),
    baselineLabsFile = file.path(dataFolder, "baseline_labs", "baselineLabs.rds"),
    outputFile = file.path(dataFolder, "eligible_cohort_feature_merged.rds")) {
  
  featureSpecs <- read.csv(
    settingsFile,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  episodeKey <- c(
    "cohortDefinitionId",
    "subjectId",
    "cohortStartDate"
  )
  
  # ------------------------------------------------------------
  # Basic checks
  # ------------------------------------------------------------
  missingEligible <- setdiff(
    episodeKey,
    names(eligibleCohort)
  )
  
  if (length(missingEligible) > 0) {
    stop(
      paste(
        "eligibleCohort is missing:",
        paste(missingEligible, collapse = ", ")
      )
    )
  }
  
  targetCohort <- eligibleCohort %>%
    dplyr::mutate(
      cohortStartDate = as.Date(cohortStartDate)
    )
  
  # One row per covariate ID for metadata.
  # priorStatin can have multiple rows in features.csv because of
  # covariate_value 1/2/3, so collapse metadata here.
  covariateMeta <- featureSpecs %>%
    dplyr::distinct(
      covariate_id,
      covariate_name,
      type
    )
  
  # ============================================================
  # 1. Non-lab features
  # ============================================================
  nonLabMeta <- covariateMeta %>%
    dplyr::filter(
      tolower(type) != "lab"
    )
  
  if (nrow(nonLabMeta) > 0 && nrow(features) > 0) {
    
    requiredFeatureColumns <- c(
      episodeKey,
      "covariateId",
      "covariateValue"
    )
    
    missingFeatureColumns <- setdiff(
      requiredFeatureColumns,
      names(features)
    )
    
    if (length(missingFeatureColumns) > 0) {
      stop(
        paste(
          "features is missing:",
          paste(missingFeatureColumns, collapse = ", ")
        )
      )
    }
    
    featuresLong <- features %>%
      dplyr::mutate(
        cohortStartDate = as.Date(cohortStartDate)
      ) %>%
      dplyr::inner_join(
        nonLabMeta,
        by = c("covariateId" = "covariate_id")
      ) %>%
      dplyr::select(
        dplyr::all_of(episodeKey),
        covariateId,
        covariateName = covariate_name,
        type,
        covariateValue
      )
    
    # Prevent silent row multiplication during pivot / join.
    duplicateFeatures <- featuresLong %>%
      dplyr::count(
        dplyr::across(
          dplyr::all_of(
            c(episodeKey, "covariateId")
          )
        ),
        name = "n"
      ) %>%
      dplyr::filter(n > 1)
    
    if (nrow(duplicateFeatures) > 0) {
      stop(
        paste0(
          "Duplicate non-lab feature records were found for the same ",
          "cohortDefinitionId + subjectId + cohortStartDate + covariateId. ",
          "Check feature extraction before merging."
        )
      )
    }
    
    featuresWide <- featuresLong %>%
      dplyr::select(
        dplyr::all_of(episodeKey),
        covariateName,
        covariateValue
      ) %>%
      tidyr::pivot_wider(
        names_from = covariateName,
        values_from = covariateValue
      )
    
    targetCohort <- targetCohort %>%
      dplyr::left_join(
        featuresWide,
        by = episodeKey
      )
    
    # Category features:
    # absence of a record means 0.
    categoryNames <- nonLabMeta %>%
      dplyr::filter(
        tolower(type) == "category"
      ) %>%
      dplyr::pull(covariate_name) %>%
      unique()
    
    categoryNames <- intersect(
      categoryNames,
      names(targetCohort)
    )
    
    if (length(categoryNames) > 0) {
      targetCohort <- targetCohort %>%
        dplyr::mutate(
          dplyr::across(
            dplyr::all_of(categoryNames),
            ~ tidyr::replace_na(.x, 0)
          )
        )
    }
  }
  
  # ============================================================
  # 2. Baseline lab features
  # ============================================================
  if (file.exists(baselineLabsFile)) {
    
    baselineLabs <- readRDS(
      baselineLabsFile
    )
    
    requiredLabColumns <- c(
      episodeKey,
      "covariateName",
      "valueAsNumber"
    )
    
    missingLabColumns <- setdiff(
      requiredLabColumns,
      names(baselineLabs)
    )
    
    if (length(missingLabColumns) > 0) {
      stop(
        paste(
          "baselineLabs is missing:",
          paste(missingLabColumns, collapse = ", ")
        )
      )
    }
    
    baselineLabs <- baselineLabs %>%
      dplyr::mutate(
        cohortStartDate = as.Date(cohortStartDate)
      )
    
    duplicateLabs <- baselineLabs %>%
      dplyr::count(
        dplyr::across(
          dplyr::all_of(
            c(episodeKey, "covariateName")
          )
        ),
        name = "n"
      ) %>%
      dplyr::filter(n > 1)
    
    if (nrow(duplicateLabs) > 0) {
      stop(
        paste0(
          "Duplicate baseline lab records were found for the same ",
          "episode + covariateName. The baseline selection in ",
          "inst/sql/CreateLabBaseline.sql should ",
          "return at most one value per lab per episode."
        )
      )
    }
    
    labsWide <- baselineLabs %>%
      dplyr::select(
        dplyr::all_of(episodeKey),
        covariateName,
        valueAsNumber
      ) %>%
      tidyr::pivot_wider(
        names_from = covariateName,
        values_from = valueAsNumber
      )
    
    targetCohort <- targetCohort %>%
      dplyr::left_join(
        labsWide,
        by = episodeKey
      )
  } else {
    warning(
      paste(
        "Baseline lab file not found:",
        baselineLabsFile
      )
    )
  }
  
  # ============================================================
  # 3. Final uniqueness check
  # ============================================================
  duplicateEpisodes <- targetCohort %>%
    dplyr::count(
      dplyr::across(
        dplyr::all_of(episodeKey)
      ),
      name = "n"
    ) %>%
    dplyr::filter(n > 1)
  
  if (nrow(duplicateEpisodes) > 0) {
    stop(
      paste0(
        "Merged cohort contains duplicate episode keys. ",
        "Expected one row per cohortDefinitionId + subjectId + cohortStartDate."
      )
    )
  }
  
  saveRDS(
    targetCohort,
    outputFile
  )
  
  invisible(targetCohort)
}
