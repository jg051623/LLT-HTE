#' Extract the non-lab covariates and each lab's BASELINE value.
#'
#' @param labWindowDays  how far before index a measurement may be
#'   and still count as baseline. 365 in 261208; it was 730 through
#'   261207, which is history rather than baseline and was also the
#'   predicate that made the MEASUREMENT scan expensive.
createFeatures <- function(connection,
                           cdmDatabaseSchema,
                           vocabularyDatabaseSchema = cdmDatabaseSchema,
                           cohortDatabaseSchema,
                           cohortTable,
                           oracleTempSchema = NULL,
                           dataFolder,
                           labWindowDays = 365) {
  
  result <- NULL
  
  featureSpecs <- read.csv(
    file.path("inst", "settings", "features.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  requiredColumns <- c(
    "covariate_id",
    "covariate_name",
    "type",
    "covariate_value",
    "concept_id",
    "excluded_concept_id"
  )
  
  missingColumns <- setdiff(requiredColumns, names(featureSpecs))
  if (length(missingColumns) > 0) {
    stop(
      paste(
        "features.csv is missing required columns:",
        paste(missingColumns, collapse = ", ")
      )
    )
  }
  
  parseConceptColumn <- function(data, columnName, isExcluded) {
    data %>%
      dplyr::transmute(
        covariate_id = as.integer(covariate_id),
        covariate_value = suppressWarnings(as.numeric(covariate_value)),
        concept_string = as.character(.data[[columnName]]),
        is_excluded = as.integer(isExcluded)
      ) %>%
      dplyr::filter(
        !is.na(concept_string),
        trimws(concept_string) != ""
      ) %>%
      # Both separators. Most rows of features.csv use ";", but a
      # long concept list is easier to paste out of ATLAS comma-
      # separated, and a row quoted that way would otherwise parse as
      # one unreadable concept id and silently contribute nothing.
      tidyr::separate_rows(concept_string, sep = "[;,]") %>%
      dplyr::mutate(
        concept_string = trimws(concept_string),
        concept_id = suppressWarnings(as.integer(concept_string))
      ) %>%
      dplyr::filter(!is.na(concept_id)) %>%
      dplyr::select(
        covariate_id,
        covariate_value,
        concept_id,
        is_excluded
      )
  }
  
  featureConcepts <- dplyr::bind_rows(
    parseConceptColumn(featureSpecs, "concept_id", FALSE),
    parseConceptColumn(featureSpecs, "excluded_concept_id", TRUE)
  ) %>%
    dplyr::distinct()
  
  if (nrow(featureConcepts) == 0) {
    stop("No concept IDs were found in features.csv")
  }
  
  sqlNumber <- function(x) {
    ifelse(is.na(x), "NULL", format(x, scientific = FALSE, trim = TRUE))
  }
  
  featureConceptRows <- apply(
    featureConcepts,
    1,
    function(x) {
      paste0(
        "(",
        x[["covariate_id"]], ", ",
        sqlNumber(as.numeric(x[["covariate_value"]])), ", ",
        x[["concept_id"]], ", ",
        x[["is_excluded"]],
        ")"
      )
    }
  )
  
  featureConceptRows <- paste(featureConceptRows, collapse = ",\n")
  
  # Labs are identified only by type = "lab" in features.csv.
  # Add any future lab/measurement variable by adding a CSV row with type = "lab".
  labSpecs <- featureSpecs %>%
    dplyr::filter(tolower(type) == "lab") %>%
    dplyr::distinct(
      covariate_id,
      covariate_name,
      plausible_lower,
      plausible_upper
    )
  
  labResults <- setNames(
    vector("list", nrow(labSpecs)),
    labSpecs$covariate_name
  )
  
  conn <- DatabaseConnector::connect(connection)
  on.exit(DatabaseConnector::disconnect(conn), add = TRUE)
  
  cohortsToCreate <- read.csv(
    file.path("inst", "settings", "CohortsToCreate.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  if (!"cohortRole" %in% names(cohortsToCreate)) {
    stop("CohortsToCreate.csv must contain a cohortRole column")
  }
  
  cohortsToCreate <- cohortsToCreate %>%
    dplyr::mutate(cohortRole = tolower(trimws(cohortRole))) %>%
    dplyr::filter(cohortRole == "target")

  # ------------------------------------------------------------
  # Concept sets, ONCE per session
  #
  # #feature_concept_sets and #lab_concept_sets are a function of
  # features.csv and of nothing else. They used to be rebuilt inside
  # the loops below -- 16 times for the features and 96 times for the
  # labs -- which meant 224 CONCEPT_ANCESTOR expansions where 14
  # distinct ones are needed. The statin block is the expensive one:
  # 44 ingredient concepts become thousands of drug concepts.
  #
  # They are SQL Server session temp tables, so they survive for as
  # long as `conn` does, which is the whole of this function.
  # ------------------------------------------------------------
  if (nrow(labSpecs) == 0) {
    stop(
      "features.csv declares no lab variables (type = \"lab\"), so ",
      "#lab_concept_sets cannot be built."
    )
  }

  writeLines("Building concept sets (once)...")

  conceptSetSql <- SqlRender::readSql(
    file.path("inst", "sql", "CreateConceptSets.sql")
  )

  conceptSetSql <- SqlRender::render(
    conceptSetSql,
    vocabulary_database_schema = vocabularyDatabaseSchema,
    feature_concept_rows = featureConceptRows,
    lab_covariate_ids = paste(
      as.integer(labSpecs$covariate_id), collapse = ", "
    )
  )

  conceptSetSql <- SqlRender::translate(
    conceptSetSql,
    targetDialect = attr(conn, "dbms"),
    tempEmulationSchema = oracleTempSchema
  )

  DatabaseConnector::executeSql(
    conn,
    conceptSetSql,
    progressBar = FALSE,
    reportOverallTime = TRUE
  )
  
  for (i in seq_len(nrow(cohortsToCreate))) {
    
    writeLines(
      paste("Creating Features for:", cohortsToCreate$name[i])
    )
    
    sql <- SqlRender::readSql(
      file.path("inst", "sql", "CreateFeatures.sql")
    )
    
    # No feature_concept_rows and no vocabulary schema: this file
    # reads #feature_concept_sets, which was built once above.
    sql <- SqlRender::render(
      sql,
      cdm_database_schema = cdmDatabaseSchema,
      target_database_schema = cohortDatabaseSchema,
      target_cohort_table = paste0(cohortTable, "final"),
      target_cohort_id = cohortsToCreate$cohortId[i]
    )
    
    sql <- SqlRender::translate(
      sql,
      targetDialect = attr(conn, "dbms"),
      tempEmulationSchema = oracleTempSchema
    )
    
    DatabaseConnector::executeSql(
      conn,
      sql,
      progressBar = TRUE,
      reportOverallTime = TRUE
    )
    
    sql <- SqlRender::readSql(
      file.path("inst", "sql", "GetFeatures.sql")
    )
    
    sql <- SqlRender::translate(
      sql,
      targetDialect = attr(conn, "dbms"),
      tempEmulationSchema = oracleTempSchema
    )
    
    features <- DatabaseConnector::querySql(conn, sql)
    names(features) <- SqlRender::snakeCaseToCamelCase(names(features))
    features <- features %>%
      dplyr::distinct(
        cohortDefinitionId,
        subjectId,
        cohortStartDate,
        covariateId,
        covariateValue,
        .keep_all = TRUE
      )
    
    result <- dplyr::bind_rows(result, features)
  }

  # ------------------------------------------------------------
  # Labs: the baseline value is SELECTED IN SQL, one row per episode
  #
  # Outside the cohort loop, one statement per lab, for every target
  # cohort at once. CreateLabBaseline.sql does the window, the
  # plausible range, the dominant unit, the same-day mean and the
  # closest-to-index pick server side and appends the survivor to
  # #lab_baseline.
  #
  # This is the change 261208 exists for. Through 261207 the whole
  # measurement window came back to R -- once per lab per cohort in
  # 261110/261207-early, then once per lab, but still every
  # measurement -- and the R-side selection threw away all but one
  # value per episode. On a CDM-scale MEASUREMENT table that transfer
  # was the slow step. Now the episode's one value is all that moves,
  # and the window is a year rather than two.
  #
  # The funnel counts and the per-unit counts come back as two small
  # tables, so narrowing the transfer does not cost the audit trail.
  # ------------------------------------------------------------
  labBaselineSql <- SqlRender::readSql(
    file.path("inst", "sql", "CreateLabBaseline.sql")
  )

  # features.csv declares a range for every lab; the sentinels are the
  # fallback for a row that does not, and are wide enough to be a
  # no-op. R keeps the real (possibly NA) bounds for the report.
  sentinelLower <- -1e30
  sentinelUpper <- 1e30

  for (j in seq_len(nrow(labSpecs))) {

    labCovariateId <- as.integer(labSpecs$covariate_id[j])
    labName <- labSpecs$covariate_name[j]

    lower <- suppressWarnings(as.numeric(labSpecs$plausible_lower[j]))
    upper <- suppressWarnings(as.numeric(labSpecs$plausible_upper[j]))

    writeLines(sprintf(
      "Lab %s (covariate_id %d): window %d days, plausible range [%s, %s]",
      labName, labCovariateId, labWindowDays,
      if (is.na(lower)) "none" else format(lower),
      if (is.na(upper)) "none" else format(upper)
    ))

    labSql <- SqlRender::render(
      labBaselineSql,
      cdm_database_schema = cdmDatabaseSchema,
      target_database_schema = cohortDatabaseSchema,
      target_cohort_table = paste0(cohortTable, "final"),
      lab_covariate_id = labCovariateId,
      lab_window_days = as.integer(labWindowDays),
      plausible_lower = if (is.na(lower)) sentinelLower else lower,
      plausible_upper = if (is.na(upper)) sentinelUpper else upper
    )

    labSql <- SqlRender::translate(
      labSql,
      targetDialect = attr(conn, "dbms"),
      tempEmulationSchema = oracleTempSchema
    )

    DatabaseConnector::executeSql(
      conn,
      labSql,
      progressBar = FALSE,
      reportOverallTime = TRUE
    )
  }

  # ------------------------------------------------------------
  # Read the three small lab tables, once each
  # ------------------------------------------------------------
  readOnce <- function(fileName) {
    sql <- SqlRender::readSql(file.path("inst", "sql", fileName))
    sql <- SqlRender::translate(
      sql,
      targetDialect = attr(conn, "dbms"),
      tempEmulationSchema = oracleTempSchema
    )
    out <- DatabaseConnector::querySql(conn, sql)
    names(out) <- SqlRender::snakeCaseToCamelCase(names(out))
    out
  }

  baselineLabs <- readOnce("GetLabBaseline.sql")
  labFunnel <- readOnce("GetLabFunnel.sql")
  labUnits <- readOnce("GetLabUnits.sql")

  # covariate_id -> covariate_name, so nothing downstream has to know
  # the numbering. mergeFeatures() pivots on covariateName.
  labNameOf <- stats::setNames(
    labSpecs$covariate_name, as.character(as.integer(labSpecs$covariate_id))
  )

  attachName <- function(x) {
    if (nrow(x) == 0) {
      x$covariateName <- character(0)
      return(x)
    }
    x$covariateName <- unname(labNameOf[as.character(x$covariateId)])
    x
  }

  baselineLabs <- attachName(baselineLabs)
  labFunnel <- attachName(labFunnel)
  labUnits <- attachName(labUnits)

  if (nrow(baselineLabs) > 0) {
    baselineLabs$cohortStartDate <- as.Date(baselineLabs$cohortStartDate)
    baselineLabs$measurementDate <- as.Date(baselineLabs$measurementDate)
  }

  # The real bounds from features.csv, including the NAs the SQL had
  # to pass as sentinels.
  labFunnel$plausibleLower <- suppressWarnings(
    as.numeric(labSpecs$plausible_lower[match(
      labFunnel$covariateId, as.integer(labSpecs$covariate_id)
    )])
  )
  labFunnel$plausibleUpper <- suppressWarnings(
    as.numeric(labSpecs$plausible_upper[match(
      labFunnel$covariateId, as.integer(labSpecs$covariate_id)
    )])
  )

  writeLines("\nLab baseline selection (all of it done in SQL):")
  if (nrow(labFunnel) > 0) {
    print(
      labFunnel[, c(
        "covariateName", "windowDays", "plausibleLower", "plausibleUpper",
        "dominantUnitConceptId", "nInWindow", "nInRange",
        "nInDominantUnit", "nEpisodes"
      )],
      row.names = FALSE
    )
  }

  for (labName in labSpecs$covariate_name) {
    labResults[[labName]] <- baselineLabs[
      baselineLabs$covariateName == labName, , drop = FALSE
    ]
  }

  dir.create(
    dataFolder,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  result <- result %>%
    dplyr::distinct(
      cohortDefinitionId,
      subjectId,
      cohortStartDate,
      covariateId,
      covariateValue,
      .keep_all = TRUE
    )
  
  saveRDS(
    result,
    file.path(dataFolder, "features.rds")
  )

  # ------------------------------------------------------------
  # Lab output
  #
  # 261208 writes the finished baseline here, in the shape
  # R/mergeFeatures.R reads (baselineLabsFile), because there is no
  # longer a separate selection step to write it. The per-lab RDS
  # files are kept so a single lab can still be inspected on its own,
  # but they now hold one row per episode rather than every
  # measurement.
  #
  # processBaselineLabs() is gone with the raw measurements it used to
  # work on; R/verifyBaselineLabs.R checks the invariants the SQL is
  # supposed to guarantee and writes the two summary CSVs.
  # ------------------------------------------------------------
  baselineFolder <- file.path(dataFolder, "baseline_labs")
  dir.create(baselineFolder, recursive = TRUE, showWarnings = FALSE)

  for (labName in names(labResults)) {
    saveRDS(
      labResults[[labName]],
      file.path(baselineFolder, paste0(labName, "_baseline.rds"))
    )
  }

  saveRDS(
    baselineLabs,
    file.path(baselineFolder, "baselineLabs.rds")
  )

  saveRDS(
    labFunnel,
    file.path(baselineFolder, "labFunnel.rds")
  )

  saveRDS(
    labUnits,
    file.path(baselineFolder, "labUnits.rds")
  )

  invisible(
    list(
      features = result,
      labs = labResults,
      baselineLabs = baselineLabs,
      labFunnel = labFunnel,
      labUnits = labUnits
    )
  )
}
