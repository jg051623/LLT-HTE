createOutcome <- function(connection,
                          cdmDatabaseSchema,
                          vocabularyDatabaseSchema = cdmDatabaseSchema,
                          cohortDatabaseSchema,
                          cohortTable,
                          oracleTempSchema = NULL,
                          dataFolder) {

  outcomeResult <- NULL

  outcomeSpecs <- read.csv(
    file.path("inst", "settings", "outcome.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  requiredColumns <- c(
    "outcome_id",
    "outcome_name",
    "type",
    "outcome_value",
    "concept_id",
    "excluded_concept_id"
  )

  missingColumns <- setdiff(requiredColumns, names(outcomeSpecs))
  if (length(missingColumns) > 0) {
    stop(
      paste(
        "outcome.csv is missing required columns:",
        paste(missingColumns, collapse = ", ")
      )
    )
  }

  parseConceptColumn <- function(data, columnName, isExcluded) {
    data %>%
      dplyr::transmute(
        outcome_id = as.integer(outcome_id),
        outcome_value = suppressWarnings(as.numeric(outcome_value)),
        concept_string = as.character(.data[[columnName]]),
        is_excluded = as.integer(isExcluded)
      ) %>%
      dplyr::filter(
        !is.na(concept_string),
        trimws(concept_string) != ""
      ) %>%
      tidyr::separate_rows(concept_string, sep = ";") %>%
      dplyr::mutate(
        concept_string = trimws(concept_string),
        concept_id = suppressWarnings(as.integer(concept_string))
      ) %>%
      dplyr::filter(!is.na(concept_id)) %>%
      dplyr::select(
        outcome_id,
        outcome_value,
        concept_id,
        is_excluded
      )
  }

  outcomeConcepts <- dplyr::bind_rows(
    parseConceptColumn(outcomeSpecs, "concept_id", FALSE),
    parseConceptColumn(outcomeSpecs, "excluded_concept_id", TRUE)
  ) %>%
    dplyr::distinct()

  if (nrow(outcomeConcepts) == 0) {
    stop("No concept IDs were found in outcome.csv")
  }

  sqlNumber <- function(x) {
    ifelse(is.na(x), "NULL", format(x, scientific = FALSE, trim = TRUE))
  }

  outcomeConceptRows <- apply(
    outcomeConcepts,
    1,
    function(x) {
      paste0(
        "(",
        x[["outcome_id"]], ", ",
        sqlNumber(as.numeric(x[["outcome_value"]])), ", ",
        x[["concept_id"]], ", ",
        x[["is_excluded"]],
        ")"
      )
    }
  )

  outcomeConceptRows <- paste(outcomeConceptRows, collapse = ",\n")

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

  for (i in seq_len(nrow(cohortsToCreate))) {

    writeLines(
      paste("Creating Outcome for:", cohortsToCreate$name[i])
    )

    sql <- SqlRender::readSql(
      file.path("inst", "sql", "CreateOutcome.sql")
    )

    sql <- SqlRender::render(
      sql,
      cdm_database_schema = cdmDatabaseSchema,
      vocabulary_database_schema = vocabularyDatabaseSchema,
      target_database_schema = cohortDatabaseSchema,
      target_cohort_table = paste0(cohortTable, "final"),
      target_cohort_id = cohortsToCreate$cohortId[i],
      outcome_concept_rows = outcomeConceptRows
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
      file.path("inst", "sql", "GetOutcome.sql")
    )

    sql <- SqlRender::translate(
      sql,
      targetDialect = attr(conn, "dbms"),
      tempEmulationSchema = oracleTempSchema
    )

    outcome <- DatabaseConnector::querySql(conn, sql)
    names(outcome) <- SqlRender::snakeCaseToCamelCase(names(outcome))

    outcomeResult <- dplyr::bind_rows(outcomeResult, outcome)
  }

  dir.create(
    dataFolder,
    recursive = TRUE,
    showWarnings = FALSE
  )

  outcomeResult <- outcomeResult %>%
    dplyr::arrange(
      cohortDefinitionId,
      subjectId,
      cohortStartDate,
      measurementDate,
      measurementId
    ) %>%
    dplyr::distinct(
      cohortDefinitionId,
      subjectId,
      cohortStartDate,
      outcomeId,
      measurementDate,
      .keep_all = TRUE
    )

  saveRDS(
    outcomeResult,
    file.path(dataFolder, "ldlOutcome.rds")
  )

  invisible(outcomeResult)
}
