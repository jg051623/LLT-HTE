createCohort <- function(connection,
                         cdmDatabaseSchema,
                         vocabularyDatabaseSchema = cdmDatabaseSchema,
                         cohortDatabaseSchema,
                         cohortTable,
                         oracleTempSchema = NULL,
                         outputFolder,
                         dataFolder) {

  if (!file.exists(dataFolder))
    dir.create(dataFolder, recursive = TRUE)

  if (!file.exists(outputFolder))
    dir.create(outputFolder, recursive = TRUE)

  conn <- DatabaseConnector::connect(connection)
  on.exit(DatabaseConnector::disconnect(conn), add = TRUE)

  # Create study cohort table structure
  sql <- SqlRender::readSql(
    file.path("inst", "sql", "CreateCohortTable.sql")
  )
  sql <- SqlRender::render(
    sql,
    cohort_database_schema = cohortDatabaseSchema,
    cohort_table = cohortTable
  )
  sql <- SqlRender::translate(
    sql,
    targetDialect = attr(conn, "dbms"),
    tempEmulationSchema = oracleTempSchema
  )
  DatabaseConnector::executeSql(
    conn,
    sql,
    progressBar = FALSE,
    reportOverallTime = FALSE
  )

  # Cohort definitions and their roles are controlled by CohortsToCreate.csv.
  pathToCsv <- file.path("inst", "settings", "CohortsToCreate.csv")
  cohortsToCreate <- read.csv(
    pathToCsv,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  requiredColumns <- c("cohortId", "name", "cohortRole")
  missingColumns <- setdiff(requiredColumns, names(cohortsToCreate))
  if (length(missingColumns) > 0) {
    stop(
      paste(
        "CohortsToCreate.csv is missing required columns:",
        paste(missingColumns, collapse = ", ")
      )
    )
  }

  allowedRoles <- c("target", "outcome", "exclude")
  invalidRoles <- setdiff(
    unique(tolower(trimws(cohortsToCreate$cohortRole))),
    allowedRoles
  )
  if (length(invalidRoles) > 0) {
    stop(
      paste(
        "Unknown cohortRole:",
        paste(invalidRoles, collapse = ", "),
        ". Allowed roles are target, outcome, exclude."
      )
    )
  }

  cohortsToCreate$cohortRole <- tolower(
    trimws(cohortsToCreate$cohortRole)
  )

  # Instantiate all cohort definitions except rows explicitly marked exclude.
  cohortsToInstantiate <- cohortsToCreate %>%
    dplyr::filter(cohortRole != "exclude")

  for (i in seq_len(nrow(cohortsToInstantiate))) {
    writeLines(
      paste(
        "Creating cohort:",
        cohortsToInstantiate$name[i],
        paste0("[", cohortsToInstantiate$cohortRole[i], "]")
      )
    )

    sql <- SqlRender::readSql(
      file.path(
        "inst",
        "sql",
        paste0(cohortsToInstantiate$name[i], ".sql")
      )
    )
    sql <- SqlRender::render(
      sql,
      cdm_database_schema = cdmDatabaseSchema,
      vocabulary_database_schema = vocabularyDatabaseSchema,
      target_database_schema = cohortDatabaseSchema,
      target_cohort_table = cohortTable,
      target_cohort_id = cohortsToInstantiate$cohortId[i]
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
  }

  writeLines("Extracting cohort records...")

  sql <- SqlRender::readSql(
    file.path("inst", "sql", "GetEligiblePatient.sql")
  )
  sql <- SqlRender::render(
    sql,
    target_database_schema = cohortDatabaseSchema,
    target_cohort_table = cohortTable
  )
  sql <- SqlRender::translate(
    sql,
    targetDialect = attr(conn, "dbms"),
    tempEmulationSchema = oracleTempSchema
  )

  cohort <- DatabaseConnector::querySql(conn, sql)
  names(cohort) <- SqlRender::snakeCaseToCamelCase(names(cohort))

  saveRDS(
    cohort,
    file.path(dataFolder, "originalCohort.rds")
  )

  targetCohortIds <- cohortsToCreate %>%
    dplyr::filter(cohortRole == "target") %>%
    dplyr::pull(cohortId)

  outcomeCohortIds <- cohortsToCreate %>%
    dplyr::filter(cohortRole == "outcome") %>%
    dplyr::pull(cohortId)

  if (length(targetCohortIds) == 0) {
    stop("No target cohort is defined in CohortsToCreate.csv")
  }

  # Outcome cohorts are kept separately.
  outcomeCohort <- cohort %>%
    dplyr::filter(cohortDefinitionId %in% outcomeCohortIds) %>%
    dplyr::select(-dplyr::any_of("rowNum"))

  if (length(outcomeCohortIds) > 0) {
    outcomeCohortForDb <- outcomeCohort
    names(outcomeCohortForDb) <-
      SqlRender::camelCaseToSnakeCase(names(outcomeCohortForDb))

    DatabaseConnector::insertTable(
      connection = conn,
      databaseSchema = cohortDatabaseSchema,
      tableName = paste0(cohortTable, "outcome"),
      data = outcomeCohortForDb,
      dropTableIfExists = TRUE,
      createTable = TRUE
    )
  }

  # Eligible analysis cohorts contain target cohorts only.
  eligibleCohort <- cohort %>%
    dplyr::filter(cohortDefinitionId %in% targetCohortIds) %>%
    #dplyr::filter(rowNum == 1) %>%
    dplyr::filter(
      as.Date(cohortStartDate) != as.Date(cohortEndDate)
    ) %>%
    dplyr::filter(!(as.Date(cohortStartDate) >= as.Date("2017-01-01") & as.Date(cohortStartDate) <= as.Date("2018-12-31"))) %>%
    dplyr::select(-rowNum)

  saveRDS(
    eligibleCohort,
    file.path(dataFolder, "eligibleCohort.rds")
  )

  # Cohort counts
  cohortCount1 <- cohort %>%
    dplyr::group_by(cohortDefinitionId) %>%
    dplyr::summarise(records = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(type = "original")

  cohortCount2 <- eligibleCohort %>%
    dplyr::group_by(cohortDefinitionId) %>%
    dplyr::summarise(records = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(type = "eligible")

  cohortCount <- dplyr::bind_rows(
    cohortCount1,
    cohortCount2
  ) %>%
    dplyr::rename(
      cohort_definition_id = cohortDefinitionId
    )

  write.csv(
    cohortCount,
    file.path(outputFolder, "CohortCounts.csv"),
    row.names = FALSE
  )

  # Upload eligible target cohorts.
  eligibleCohortForDb <- eligibleCohort
  names(eligibleCohortForDb) <-
    SqlRender::camelCaseToSnakeCase(names(eligibleCohortForDb))

  DatabaseConnector::insertTable(
    connection = conn,
    databaseSchema = cohortDatabaseSchema,
    tableName = paste0(cohortTable, "final"),
    data = eligibleCohortForDb,
    dropTableIfExists = TRUE,
    createTable = TRUE
  )

  writeLines("Extracting cohort records... Finished!")

  invisible(
    list(
      originalCohort = cohort,
      eligibleCohort = eligibleCohort,
      outcomeCohort = outcomeCohort
    )
  )
}
