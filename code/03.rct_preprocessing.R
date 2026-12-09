# ============================================================
# 03.rct_preprocessing.R
# External validation dataset: RACING randomized trial.
#
# 261110 runs this once per analysis setting: the workbook parse is
# shared, but the factor levels and the winsorizing bounds RACING is
# aligned to belong to that setting's training data.
#
# RACING randomized two of the four arms (high-intensity statin
# monotherapy and moderate-intensity statin + ezetimibe). W is coded
# with the full four-arm level set anyway, so the model can be asked
# for the counterfactual 1-year LDL of a trial participant under the
# two arms the trial did not contain.
#
# Input : Statin_250514.xlsx  (Study == 0 -> RACING)
#         RACING_lab.xlsx     (AST/ALT/HbA1c etc.)
# Output: Data/racing.rds
#
# Fixes relative to 261016/R/2.RACING_preprocessing*.R
#
#  (1) Base_Statin / Base_Ezetimibe are NUMERIC (0/1/2/3 and 0/1) in
#      Statin_250514.xlsx. The old scripts compared them against the
#      strings '1900-01-03 UTC' etc., so every case_when() arm was
#      FALSE and priorStatin / priorEzetimibe came out all-NA. Because
#      priorStatin is a model covariate, that silently destroyed the
#      external validation. They are now read as numbers.
#
#  (2) Survival time used a hard-coded 1095 days for every patient
#      without an event. 105 RACING patients have no event and
#      FU_Days < 1095 (median 217 days); giving them 1095 days of
#      event-free time is immortal-time bias. Censoring now uses
#      FU_Days.
#
#  (3) The lab merge dropped patients on complete-case filters over
#      ast / alt / hba1c even when those variables were not in the
#      model. HbA1c alone is missing for ~600 patients. Lab
#      completeness is now required only for the labs this setting's
#      predictor sets actually ask for -- but for ALL of them, once,
#      in section 8b, so the predictor sets are compared on one
#      population instead of each on its own.
#
#  (4) The outcome was renamed ldl1year in one script and ldlAt1Year
#      in another while the model read ldlAt1Year. One name now.
#
#  (5) Lab columns were selected by hard-coded positions 207:214.
#      Positions are still used (the workbook has duplicate header
#      names) but they are verified against the expected headers and
#      the script stops if the workbook layout changed.
# ============================================================

if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Package 'readxl' is required.")
}

config <- analysisConfig

if (is.null(currentSetting)) {
  stop("No setting is active. Call useSetting(\"ascvd_ldl\") first.")
}

racingFile <- "Statin_250514.xlsx"
racingLabFile <- "RACING_lab.xlsx"

if (!file.exists(racingFile)) {
  stop("Not found: ", racingFile)
}

# ------------------------------------------------------------
# Parse the workbooks.
#
# 261110 runs this file once per analysis setting, because the
# factor levels and the winsorizing bounds RACING is aligned to
# are the ones of that setting's training data. The parse itself
# does not depend on the setting and reads two large workbooks,
# so it is done once per session and cached in the global
# environment.
# ------------------------------------------------------------
parseRacingWorkbook <- function() {

  raw <- readxl::read_excel(racingFile)

  df <- raw %>%
    dplyr::filter(Study == 0)   # RACING only

  message("RACING randomized: ", nrow(df))

  # ------------------------------------------------------------
  # 1. Laboratory workbook (optional)
  # ------------------------------------------------------------
  labColumnPositions <- c(1, 207:214)
  labColumnNames <- c(
    "Number", "ast", "alt", "ck", "hba1c",
    "hba1c65", "urate", "glucose", "crp"
  )
  labExpectedHeaders <- c(
    "Number", "AST", "ALT", "CK", "HBA1C_B",
    "HBA1C_B_6.5more", "Urate", "GLUCOSE_B", "CRP"
  )

  if (file.exists(racingLabFile)) {

    dataLab <- suppressMessages(
      readxl::read_excel(racingLabFile, .name_repair = "minimal")
    )
    dataLab <- as.data.frame(dataLab)

    if (ncol(dataLab) < max(labColumnPositions)) {
      stop(
        "RACING_lab.xlsx has ", ncol(dataLab),
        " columns; expected at least ", max(labColumnPositions)
      )
    }

    observedHeaders <- names(dataLab)[labColumnPositions]

    if (!identical(observedHeaders, labExpectedHeaders)) {
      stop(
        "RACING_lab.xlsx column layout changed.\n",
        "  expected: ", paste(labExpectedHeaders, collapse = ", "), "\n",
        "  found   : ", paste(observedHeaders, collapse = ", "), "\n",
        "Update labColumnPositions in 03.rct_preprocessing.R."
      )
    }

    dataLab <- dataLab[, labColumnPositions]
    colnames(dataLab) <- labColumnNames

    # Character-coded missingness ("ND", "NA", "") before as.numeric().
    dataLab <- dataLab %>%
      dplyr::mutate(
        dplyr::across(
          -Number,
          ~ suppressWarnings(as.numeric(
            dplyr::na_if(dplyr::na_if(dplyr::na_if(
              trimws(as.character(.x)), "ND"), "NA"), "")
          ))
        )
      ) %>%
      dplyr::distinct(Number, .keep_all = TRUE)

    df <- df %>%
      dplyr::left_join(dataLab, by = "Number")

  } else {
    warning("RACING_lab.xlsx not found; ast/alt/hba1c will be NA.")
    for (v in setdiff(labColumnNames, "Number")) df[[v]] <- NA_real_
  }

  # ------------------------------------------------------------
  # 2. Treatment
  #    Group 1 = moderate-intensity statin + ezetimibe
  #            = RWD cohort 1855 = W 1
  #    Group 0 = high-intensity statin monotherapy
  #            = RWD cohort 1853 = W 0
  #    Sanity-checked against mean 1-year LDL below.
  # ------------------------------------------------------------
  #    261110: W is an arm CODE, not 0/1, because the RWD model has
  #    four arms. RACING contains two of them, named by
  #    analysisConfig$racingArmMap.
  groupValues <- sort(unique(stats::na.omit(as.integer(df$Group))))

  if (!all(as.character(groupValues) %in% names(analysisConfig$racingArmMap))) {
    stop(
      "RACING Group has values with no arm mapping: ",
      paste(groupValues, collapse = ", "),
      ". Known: ", paste(names(analysisConfig$racingArmMap), collapse = ", "),
      " (analysisConfig$racingArmMap)."
    )
  }

  df <- df %>%
    dplyr::mutate(
      W = unname(
        analysisConfig$racingArmMap[as.character(as.integer(Group))]
      )
    )

  ldlByArm <- df %>%
    dplyr::group_by(W) %>%
    dplyr::summarise(
      n = dplyr::n(),
      ldlBase = mean(LDL_Base, na.rm = TRUE),
      ldl1Year = mean(LDL_1Y, na.rm = TRUE),
      .groups = "drop"
    )
  print(as.data.frame(ldlByArm))

  # The combination arm should have the lower mean 1-year LDL. If it
  # does not, the Group coding or the arm map is wrong, and every
  # downstream contrast would carry the wrong sign.
  combinationArm <- unname(analysisConfig$racingArmMap[["1"]])
  monoArm <- unname(analysisConfig$racingArmMap[["0"]])

  if (all(c(combinationArm, monoArm) %in% ldlByArm$W)) {
    if (
      ldlByArm$ldl1Year[ldlByArm$W == combinationArm] >=
        ldlByArm$ldl1Year[ldlByArm$W == monoArm]
    ) {
      warning(
        "Arm '", combinationArm, "' does not have the lower mean 1-year ",
        "LDL. Check analysisConfig$racingArmMap against the RACING ",
        "Group coding."
      )
    }
  }

  # ------------------------------------------------------------
  # 3. Prior lipid-lowering therapy
  #    Base_Statin   : 0 none, 1 low, 2 moderate, 3 high
  #    Base_Ezetimibe: 0 / 1
  #    Same coding as features.csv priorStatin / priorEzetimibe.
  #
  #    The workbook cells are formatted as dates, so readxl hands these
  #    two columns back as POSIXct and the small integers arrive as
  #    Excel day numbers:
  #
  #      1899-12-31 -> 0    1900-01-01 -> 1
  #      1900-01-02 -> 2    1900-01-03 -> 3
  #
  #    Writing the mapping out by hand against the printed strings
  #      case_when(Base_Statin == '1900-01-03 UTC' ~ 3, ...)
  #    works, but only for whichever type the column happens to have on
  #    the day it is run: it is FALSE for every row the moment readxl or
  #    the workbook returns real numbers instead, and that is exactly
  #    how priorStatin became all-NA before. decodeExcelOrdinal()
  #    therefore converts back from the day number and accepts the
  #    numeric and character spellings as well, so the result is the
  #    same 0-3 coding whichever way the column was read.
  # ------------------------------------------------------------

  #' Recover a small-integer code from a column Excel stored as a date.
  #'
  #' @param x        the column as readxl returned it
  #' @param varName  name, for messages
  #' @param allowed  the integer codes the variable is allowed to take
  decodeExcelOrdinal <- function(x, varName, allowed) {

    # Excel day 0. Day 1 is 1900-01-01, so the offset is one day.
    excelOrigin <- as.Date("1899-12-31")

    fromDate <- function(d) {
      as.integer(round(as.numeric(d - excelOrigin)))
    }

    if (inherits(x, "POSIXct") || inherits(x, "POSIXt")) {
      decoded <- fromDate(as.Date(format(x, "%Y-%m-%d")))
      how <- "date (POSIXct) -> Excel day number"

    } else if (inherits(x, "Date")) {
      decoded <- fromDate(x)
      how <- "date (Date) -> Excel day number"

    } else if (is.numeric(x)) {
      decoded <- as.integer(round(x))
      how <- "numeric, used as-is"

    } else {
      chr <- trimws(as.character(x))
      chr[chr %in% c("", "NA", "ND", ".", "-")] <- NA_character_

      asNumber <- suppressWarnings(as.numeric(chr))

      if (all(is.na(chr) | !is.na(asNumber))) {
        decoded <- as.integer(round(asNumber))
        how <- "character number -> integer"
      } else {
        # Strings such as "1900-01-03 UTC"; strptime ignores the suffix.
        asDate <- suppressWarnings(as.Date(chr))
        if (all(is.na(chr) | !is.na(asDate))) {
          decoded <- fromDate(asDate)
          how <- "character date -> Excel day number"
        } else {
          stop(
            varName, " is neither numeric, a date, nor a parseable ",
            "character version of either. Example values: ",
            paste(utils::head(unique(chr[!is.na(chr)]), 5), collapse = ", ")
          )
        }
      }
    }

    observed <- sort(unique(stats::na.omit(decoded)))

    message(sprintf(
      "  %-15s %-34s decoded values: %s",
      varName, paste0("[", how, "]"), paste(observed, collapse = ", ")
    ))

    if (!all(observed %in% allowed)) {
      stop(
        varName, " decoded to ", paste(observed, collapse = ", "),
        " but only ", paste(allowed, collapse = "/"), " are valid.
  ",
        "Raw class: ", paste(class(x), collapse = "/"),
        "; raw examples: ",
        paste(utils::head(unique(as.character(x)), 5), collapse = ", "), "
  ",
        "Check how ", varName, " is stored in ", racingFile, "."
      )
    }

    decoded
  }

  cat("
  Decoding prior lipid-lowering therapy:
  ")

  priorStatinDecoded <- decodeExcelOrdinal(
    df$Base_Statin, "Base_Statin", allowed = 0:3
  )
  priorEzetimibeDecoded <- decodeExcelOrdinal(
    df$Base_Ezetimibe, "Base_Ezetimibe", allowed = 0:1
  )

  # A column read as a date has one failure mode the value check cannot
  # see: if every cell decodes to the same code the variable is constant
  # and carries no information, which is what a wrong mapping looks like.
  if (length(unique(stats::na.omit(priorStatinDecoded))) < 2) {
    warning(
      "Base_Statin decoded to a single value; it will contribute ",
      "nothing to the model. Verify the column in ", racingFile, "."
    )
  }

  # 261207: priorStatin is BINARY -- any statin at baseline -- and so
  # is priorEzetimibe. The intensity ordinal stays beside them as
  # baseStatinIntensity for descriptive tables only, and never enters
  # a model.
  #
  # Intensity is the part of this variable that does NOT harmonize
  # with the RWD. RACING's Base_Statin is the therapy a participant
  # was ON at randomization; the RWD ordinal it used to be matched
  # against was the intensity of the single most recent prescription
  # within a year, which includes people who stopped months earlier.
  # "Was receiving statin therapy" means the same thing in both
  # sources; "was receiving a high-intensity statin" does not.
  df <- df %>%
    dplyr::mutate(
      baseStatinIntensity = priorStatinDecoded,
      priorStatin = dplyr::if_else(
        is.na(priorStatinDecoded), NA_integer_,
        as.integer(priorStatinDecoded > 0L)
      ),
      priorEzetimibe = dplyr::if_else(
        is.na(priorEzetimibeDecoded), NA_integer_,
        as.integer(priorEzetimibeDecoded > 0L)
      )
    )

  cat("\n  Baseline statin intensity (0 none, 1 low, 2 moderate, 3 high),\n")
  cat("  descriptive only -- the model sees the binary below:\n")
  print(table(baseStatinIntensity = df$baseStatinIntensity, useNA = "ifany"))
  cat("\n  priorStatin (binary, the modelled variable):\n")
  print(table(priorStatin = df$priorStatin, useNA = "ifany"))
  cat("\n  priorEzetimibe (binary, the modelled variable):\n")
  print(table(priorEzetimibe = df$priorEzetimibe, useNA = "ifany"))

  # ------------------------------------------------------------
  # 4. Harmonize names to the RWD dataset
  # ------------------------------------------------------------
  df <- df %>%
    dplyr::rename(
      height = HEIGHT,
      weight = WEIGHT,
      ldl = LDL_Base,
      tg = TG_Base,
      hdl = HDL_Base,
      totalChol = totalChol_Base,
      priorMi = PRE_MI,
      priorPci = PRE_PCI,
      priorCabg = PRE_CABG,
      priorStroke = PRE_CVA,
      priorCkd = CKD,
      pad = PAD,
      htn = HYPERTENSION,
      dm = Diabetes,
      ldlAt1Year = LDL_1Y
    ) %>%
    dplyr::mutate(
      # Recompute BMI the same way as the RWD, rather than trusting the
      # stored BMI column, so the two datasets are on the same scale.
      bmi = dplyr::if_else(
        !is.na(height) & !is.na(weight) & height > 0,
        weight / (height / 100)^2,
        as.numeric(BMI)
      ),
      priorRevas = dplyr::if_else(priorPci == 1 | priorCabg == 1, 1L, 0L)
    )

  # ------------------------------------------------------------
  # 5. Event outcomes and follow-up time
  #
  #    *_Days columns are set to 1095 when the event did not happen, so
  #    pmin() over them gives the first event day. For patients without
  #    any event the time at risk is FU_Days, which can be shorter than
  #    1095 (105 patients, median 217 days). Using FU_Days avoids
  #    crediting them with event-free time they were never observed for.
  # ------------------------------------------------------------
  eventColumns <- c(
    "DEATH", "MI", "Coronaryrevascularization", "Stroke",
    "DEATH_Days", "MI_Days", "Revasc_Days", "Stroke_Days", "FU_Days"
  )
  absentEvent <- setdiff(eventColumns, names(df))
  if (length(absentEvent) > 0) {
    stop(
      "RACING is missing event columns: ",
      paste(absentEvent, collapse = ", ")
    )
  }

  maxDays <- analysisConfig$survivalMaxDays

  df <- df %>%
    dplyr::mutate(
      primaryEvent = as.integer(
        DEATH == 1 | MI == 1 |
          Coronaryrevascularization == 1 | Stroke == 1
      ),

      firstEventDay = pmin(
        dplyr::if_else(DEATH == 1, DEATH_Days, Inf),
        dplyr::if_else(MI == 1, MI_Days, Inf),
        dplyr::if_else(Coronaryrevascularization == 1, Revasc_Days, Inf),
        dplyr::if_else(Stroke == 1, Stroke_Days, Inf),
        na.rm = TRUE
      ),

      primaryEventDays = dplyr::if_else(
        primaryEvent == 1L,
        pmin(firstEventDay, maxDays),
        pmin(FU_Days, maxDays)
      )
    )

  # A zero-length follow-up cannot contribute to a time-to-event model.
  nZeroTime <- sum(df$primaryEventDays <= 0, na.rm = TRUE)
  if (nZeroTime > 0) {
    message(
      "Setting ", nZeroTime,
      " non-positive follow-up times to 0.5 days."
    )
    df$primaryEventDays[df$primaryEventDays <= 0] <- 0.5
  }

  cat("\nPrimary events: ", sum(df$primaryEvent), " / ", nrow(df), "\n", sep = "")
  print(
    df %>%
      dplyr::group_by(W) %>%
      dplyr::summarise(
        n = dplyr::n(),
        events = sum(primaryEvent),
        rate = 100 * mean(primaryEvent),
        medianFu = stats::median(primaryEventDays),
        .groups = "drop"
      )
  )

  # Secondary time-to-event outcomes, same censoring rule.
  makeTimeToEvent <- function(data, eventCol, dayCol, newEvent, newTime) {
    data[[newEvent]] <- as.integer(data[[eventCol]] == 1)
    data[[newTime]] <- dplyr::if_else(
      data[[newEvent]] == 1L,
      pmin(data[[dayCol]], maxDays),
      pmin(data$FU_Days, maxDays)
    )
    data[[newTime]][data[[newTime]] <= 0] <- 0.5
    data
  }

  secondaryOutcomes <- list(
    c("CV_Death", "CV_death_Days", "cvDeath", "cvDeathDays"),
    c("DEATH", "DEATH_Days", "allDeath", "allDeathDays"),
    c("MI", "MI_Days", "mi", "miDays"),
    c("Coronaryrevascularization", "Revasc_Days", "revasc", "revascDays"),
    c("Stroke", "Stroke_Days", "stroke", "strokeDays"),
    c("New_Diabetes", "medi_start_NewDM", "newDm", "newDmDays")
  )

  for (spec in secondaryOutcomes) {
    if (all(spec[1:2] %in% names(df))) {
      df <- makeTimeToEvent(df, spec[1], spec[2], spec[3], spec[4])
    }
  }


  df
}

if (!exists(".racingParsed", envir = globalenv())) {
  assign(".racingParsed", parseRacingWorkbook(), envir = globalenv())
} else {
  message("RACING: reusing the workbook parsed earlier in this session.")
}

df <- get(".racingParsed", envir = globalenv())

# ------------------------------------------------------------
# 6. Analysis population for the LDL model
#    1-year LDL must be observed. Predictor completeness is forced
#    once, in section 8b, over the union of this setting's predictor
#    sets -- so every set is scored on the same participants.
# ------------------------------------------------------------
racingFull <- df

racing <- df %>%
  dplyr::filter(!is.na(ldlAt1Year))

message(
  "RACING with observed 1-year LDL: ", nrow(racing),
  " of ", nrow(df)
)

# ------------------------------------------------------------
# 6b. The ratio outcomes: log(1-year LDL / baseline LDL)
#
# Built here the same way 02 builds it for the RWD -- from the
# observed baseline LDL. RACING records both, so almost nobody should
# be lost; the count is printed so that "almost" stays checkable.
#
# Both ratio outcomes get a column, and in RACING they are the SAME
# column. That is not a shortcut, it is what the definitions reduce
# to here: RACING is never imputed (see section 7), so there is no
# imputed baseline to divide by, and section 8b has already required
# a recorded `ldl` of everyone who stays. The lnRatioImputed settings
# therefore validate against exactly the trial participants the
# lnRatio settings do, and the only thing that differs between those
# two settings is the RWD development population -- which is the
# comparison they were created to make.
# ------------------------------------------------------------
ratioOutcomeVar <- config$outcomes$lnRatio$var
ratioImputedOutcomeVar <- config$outcomes$lnRatioImputed$var

racing$ldlBaselineObserved <- suppressWarnings(as.numeric(racing$ldl))

racing[[ratioOutcomeVar]] <- dplyr::if_else(
  !is.na(racing$ldlAt1Year) &
    !is.na(racing$ldlBaselineObserved) &
    racing$ldlBaselineObserved > 0 &
    racing$ldlAt1Year > 0,
  log(as.numeric(racing$ldlAt1Year) / racing$ldlBaselineObserved),
  NA_real_
)

racing[[ratioImputedOutcomeVar]] <- racing[[ratioOutcomeVar]]

message(
  "RACING with a usable lnLdlRatio: ",
  sum(!is.na(racing[[ratioOutcomeVar]])), " of ", nrow(racing),
  " (lnLdlRatioImputed is the same column; RACING is not imputed)"
)

# ------------------------------------------------------------
# 7. Types, aligned with the RWD dataset
# ------------------------------------------------------------
# Written by 02 into the CURRENT setting's folder. It is required:
# without it RACING would keep its own factor levels and its own
# scale, and model.matrix() would then build different columns for
# RACING than for the training data.
rwdInfoFile <- file.path(dataFolder, "rwd_preprocess_info.rds")

if (!file.exists(rwdInfoFile)) {
  stop(
    "Not found: ", rwdInfoFile,
    "\nRun 02.rwd_preprocessing.R for this setting first."
  )
}

rwdInfo <- readRDS(rwdInfoFile)

# The predictors of THIS setting, so RACING is harmonized on exactly
# the columns the model will be fitted on. In a new-user setting that
# excludes priorStatin and priorEzetimibe, which matters: a variable
# that is constant in train would otherwise force every RACING
# participant with prior therapy to NA when the factor levels are
# aligned below, and 07 would then silently delete them. See the
# full-population assertion at the end of this section.
predictorCandidates <- activePredictorVariables(currentSetting)
numericCandidates <- predictorCandidates$numeric
categoryCandidates <- predictorCandidates$category

absentNumeric <- setdiff(numericCandidates, names(racing))
absentCategory <- setdiff(categoryCandidates, names(racing))

if (length(absentNumeric) > 0 || length(absentCategory) > 0) {
  stop(
    "Predictor sets reference columns RACING does not have:\n",
    "  numeric : ", paste(absentNumeric, collapse = ", "), "\n",
    "  category: ", paste(absentCategory, collapse = ", "), "\n",
    "Drop them from predictorSets in 01.config.R, or map them here."
  )
}

racing <- racing %>%
  dplyr::mutate(
    dplyr::across(dplyr::all_of(numericCandidates), as.numeric),
    dplyr::across(
      dplyr::all_of(categoryCandidates),
      ~ as.factor(as.character(.x))
    ),
    ldlAt1Year = as.numeric(ldlAt1Year),
    # Every arm of the RWD model is a level here, including the two
    # RACING does not contain. Keeping them means the counterfactual
    # design matrices for those arms can still be built, which is how
    # the model is asked "what would this trial participant's LDL have
    # been on moderate monotherapy".
    W = factor(as.character(W), levels = rwdInfo$arms)
  )

if (anyNA(racing$W)) {
  stop(
    "RACING contains arm codes that are not in the RWD model: ",
    paste(setdiff(unique(as.character(racing$W)), rwdInfo$arms),
          collapse = ", ")
  )
}

cat("\nRACING arms, on the RWD model's level set:\n")
print(table(arm = racing$W))

# Levels must match the levels the model was trained on, otherwise
# model.matrix() produces different dummy columns.
{
  for (v in intersect(categoryCandidates, names(rwdInfo$factorLevels))) {
    trainLevels <- rwdInfo$factorLevels[[v]]
    newLevels <- setdiff(
      as.character(unique(racing[[v]])),
      trainLevels
    )
    if (length(newLevels) > 0) {
      warning(
        "RACING variable '", v, "' has levels not seen in RWD train: ",
        paste(newLevels, collapse = ", "),
        ". These rows will get all-zero dummies for this variable."
      )
    }
    racing[[v]] <- factor(as.character(racing[[v]]), levels = trainLevels)
  }

  # 261207: RACING keeps its measured values. No plausible-range
  # filter and no winsorizing.
  #
  # 261110 clipped every continuous predictor into a range learned
  # from the RWD training set. That silently reshaped the external
  # validation set to look like the development set, which is the one
  # thing an external validation must not do -- if RACING sits outside
  # the range the model was fitted on, that IS the finding, and the
  # calibration plots should show it rather than hide it.
  #
  # The plausible range in features.csv is likewise not applied here:
  # it exists to catch CDM recording errors, and the trial values are
  # protocol-collected and already clean. A spline asked to evaluate
  # outside its boundary knots extrapolates linearly, which is a
  # visible, bounded behaviour -- and 02 writes lab_implausible.csv so
  # the RWD side of the comparison is documented.
}

# ------------------------------------------------------------
# 8. Missingness, BEFORE the analysis population is fixed
#
# RACING is NOT imputed -- 02 imputes the RWD predictors. So this
# table does not say "how much is invented", it says which variable
# costs how many participants, which is what decides the size of the
# external validation.
# ------------------------------------------------------------
racingMissing <- missingnessByArm(
  racing, numericCandidates, armVar = "W",
  label = "racing", stage = "before the common complete-case filter"
)
if (!is.null(racingMissing)) {
  racingMissing$setting <- currentSetting
  saveTable(racingMissing, "racing_missingness")

  cat("\nRACING missingness per predictor, before the common",
      "complete-case filter:\n")
  print(
    racingMissing[racingMissing$arm == "Overall",
                  c("variable", "n", "nMissing", "percentMissing")],
    digits = 3, row.names = FALSE
  )
}

# ------------------------------------------------------------
# 8b. ONE RACING analysis population, fixed by the widest predictor
#     set this setting fits
#
# numericCandidates / categoryCandidates above are the UNION over
# every active predictor set of this setting -- i.e. exactly the
# variables the largest set asks for. Requiring all of them here, in
# one place, means every predictor set and every learner is scored on
# the SAME trial participants.
#
# 261110 and the first 261207 draft left this to completeForSet() in
# 07, which subsets per predictor set. RACING is the only dataset
# where that bites: it is not imputed, so a set that asks for bmi and
# the comorbidity flags kept fewer participants than a set that asks
# for age, sex and the labs. The racing rows of
# step1_model_comparison.csv were then RMSEs over different subsets of
# the trial, which is not a model comparison -- and the per-set n that
# would have revealed it sat in a different column of the same table.
#
# The cost is explicit and is reported below: the common population is
# as small as the hungriest predictor set makes it. That is the price
# of a comparison that means something, and it is paid once rather
# than silently per set.
# ------------------------------------------------------------
commonPredictors <- c(numericCandidates, categoryCandidates)

nBeforeCommon <- nrow(racing)
completeRacing <- stats::complete.cases(racing[commonPredictors])

lostPerVariable <- vapply(
  commonPredictors,
  function(v) sum(is.na(racing[[v]])),
  integer(1)
)

racing <- racing[completeRacing, , drop = FALSE]

cat("\nCommon RACING analysis population (complete on all ",
    length(commonPredictors), " predictors of the widest set):\n", sep = "")
cat("  ", nBeforeCommon, " -> ", nrow(racing),
    " participants (", nBeforeCommon - nrow(racing), " dropped)\n", sep = "")

if (any(lostPerVariable > 0)) {
  cat("  variables responsible (counted before the filter, so these\n")
  cat("  overlap where a participant is missing more than one):\n")
  print(sort(lostPerVariable[lostPerVariable > 0], decreasing = TRUE))
}

if (nrow(racing) == 0) {
  stop(
    "No RACING participant is complete on every predictor of setting ",
    currentSetting, " (", paste(commonPredictors, collapse = ", "),
    "). Drop the variable responsible from predictorSets in 01.config.R."
  )
}

print(table(arm = racing$W))

racingCommonPopulation <- data.frame(
  setting = currentSetting,
  nWithOutcome = nBeforeCommon,
  nCommon = nrow(racing),
  nDropped = nBeforeCommon - nrow(racing),
  variable = names(lostPerVariable),
  nMissing = unname(lostPerVariable),
  row.names = NULL,
  stringsAsFactors = FALSE
)
saveTable(racingCommonPopulation, "racing_common_population")

# RACING is used WHOLE, in every setting, including the new-user
# ones -- see analysisConfig$racingUseFullPopulation. The trial
# randomized a largely statin-experienced population, so restricting
# it to the subset that matches a new-user development cohort would
# throw away most of the only external validation this study has.
#
# The failure mode this guards against is silent: if a predictor the
# setting keeps is constant in RWD train, aligning factor levels just
# above turns every RACING participant with a different value into
# NA, and 07 deletes them without anything saying so.
# Read off lostPerVariable, which was counted in 8b BEFORE the common
# complete-case filter. Asking racing[[v]] for NAs here would always
# answer zero -- the filter has already removed those rows -- so the
# check has to use the pre-filter counts or it asserts nothing.
#
# A categorical predictor is either recorded for a trial participant
# or it is not, and RACING records all of them, so any NA in a
# CATEGORY column is the level-alignment failure and not ordinary
# missingness. That is what makes this a usable signal where the same
# count on a numeric column would just be a missing lab.
if (isTRUE(config$racingUseFullPopulation)) {
  lostToLevels <- lostPerVariable[
    intersect(categoryCandidates, names(lostPerVariable))
  ]
  if (any(lostToLevels > 0)) {
    warning(
      "RACING lost participants to factor-level alignment in setting ",
      currentSetting, ": ",
      paste(sprintf("%s n=%d", names(lostToLevels)[lostToLevels > 0],
                    lostToLevels[lostToLevels > 0]), collapse = ", "),
      ". racingUseFullPopulation is TRUE, so this is not intended. ",
      "A predictor that is constant in RWD train must be listed in ",
      "settings$excludePredictors for this setting."
    )
  } else {
    message(
      "RACING keeps every participant whose predictors are recorded: ",
      nrow(racing), " of ", nBeforeCommon,
      " with an observed 1-year LDL. None was lost to factor-level ",
      "alignment."
    )
  }
}

# ------------------------------------------------------------
# 9. Save
# ------------------------------------------------------------
saveRDS(racing, file.path(dataFolder, "racing.rds"))
saveRDS(racingFull, file.path(dataFolder, "racing_full.rds"))

if (requireNamespace("tableone", quietly = TRUE)) {
  tabRacing <- tableone::CreateTableOne(
    vars = c(categoryCandidates, numericCandidates),
    data = racing,
    strata = "W",
    test = FALSE
  )
  saveTable(
    as.data.frame(print(tabRacing, smd = TRUE, printToggle = FALSE)) %>%
      tibble::rownames_to_column("variable"),
    "baseline_racing"
  )
  rm(tabRacing)
}

message("RACING preprocessing done.")
