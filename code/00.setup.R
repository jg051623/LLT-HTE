# ============================================================
# 00.setup.R
# Library paths, packages, folders, generic helpers.
#
# Source this first. Every other script in ./code assumes the
# objects defined here exist.
#
# 261110 differs from 261106 in two places:
#   - the four analysis settings each own a folder, and useSetting()
#     repoints dataFolder / plotFolder / tableFolder at it, so no
#     script has to know which setting it is running inside
#   - rlearner is optional. The X-, R- and DR-learners are not part
#     of this design, and the S-/T-learners here are plain glmnet and
#     xgboost, so a missing rlearner is no longer fatal.
# ============================================================

# ------------------------------------------------------------
# 1. Library path
#    site-library is not duplicated in this folder; it is reused
#    from the previous study folder when present.
# ------------------------------------------------------------
libCandidates <- c(
  "./site-library",
  "../261016/site-library"
)

for (lib in libCandidates) {
  if (dir.exists(lib)) {
    .libPaths(lib)
    break
  }
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(splines)
  library(glmnet)
  library(caret)
  library(ggplot2)
})

# ------------------------------------------------------------
# rlearner
#
# ./rlearner is a complete, installable source package, not just
# reference material. The S-/T-/X-/R-learner engines are called from
# it (the DR-learner is ours, in 05.learners.R).
#
# BUILD IT ONCE, before the first run:
#
#   R CMD build rlearner
#   R CMD INSTALL --library=site-library rlearner_1.1.0.tar.gz
#
# or straight from the directory, skipping the tarball:
#
#   R CMD INSTALL --library=site-library rlearner
#
# or from inside R:
#
#   install.packages("rlearner", repos = NULL, type = "source")
#
# Needs only what DESCRIPTION Imports: splines, stats, xgboost,
# stringr, glmnet, caret. KRLS2 / causalLearning are Suggests, used
# by the kernel learners and their tests, and are not needed here.
#
# Load order used below:
#
#  1. Installed package, if one is reachable on .libPaths(). This is
#     also the case on the analysis server, where rlearner 1.1.0
#     already sits in 261016/site-library.
#
#  2. Source fallback: rlearner/R/*.R sourced into the global
#     environment. It works -- it is tested -- but it is a safety net,
#     not the intended route: S3 methods land in globalenv, and
#     upstream's `evaluation_log[, metric]` in cvboost.R depends on
#     data.table's cedta() being FALSE inside a package namespace, so
#     it silently breaks every boosted learner when sourced instead.
#     See the LOCAL FIX note in rlearner/R/cvboost.R.
#
# The kernel learners (skern/tkern/xkern/rkern/ukern, cvkern) ship for
# completeness but are never called by this study.
# ------------------------------------------------------------
loadRlearner <- function() {
  if (requireNamespace("rlearner", quietly = TRUE)) {
    library(rlearner)
    return(invisible("package"))
  }

  rlearnerFiles <- list.files(
    file.path("rlearner", "R"),
    pattern = "\\.R$",
    full.names = TRUE
  )

  if (length(rlearnerFiles) == 0) {
    stop(
      "rlearner is neither installed nor available as source in ./rlearner/R.\n",
      "Either install it:  R CMD INSTALL rlearner\n",
      "or restore the ./rlearner folder."
    )
  }

  # utils.R defines sanitize_input/sanitize_x used by every learner.
  rlearnerFiles <- c(
    grep("utils\\.R$", rlearnerFiles, value = TRUE),
    grep("cvboost\\.R$", rlearnerFiles, value = TRUE),
    setdiff(
      rlearnerFiles,
      grep("utils\\.R$|cvboost\\.R$", rlearnerFiles, value = TRUE)
    )
  )

  for (f in rlearnerFiles) {
    source(f, local = globalenv())
  }

  invisible("source")
}

# 261110 does not call rlearner. The S-/T-learners here are glmnet
# and xgboost directly, and the meta-learners that needed rlearner
# (X, R, U) are not part of this design -- all three orthogonalize a
# BINARY contrast against a binary propensity, neither of which is
# defined over four arms.
#
# The installed package is attached when present, so the 261106
# scripts can be sourced alongside these. The source fallback in
# loadRlearner() is deliberately NOT used: sourcing it into globalenv
# silently breaks its boosted learners (see the LOCAL FIX note in
# rlearner/R/cvboost.R), and nothing here would notice.
rlearnerSource <- if (requireNamespace("rlearner", quietly = TRUE)) {
  library(rlearner)
  "package"
} else {
  "absent (not needed in 261110)"
}
message("rlearner: ", rlearnerSource)

hasXgboost <- requireNamespace("xgboost", quietly = TRUE)

# ------------------------------------------------------------
# 2. Folders
#
# Two levels:
#   rootDataFolder   shared inputs that every setting reads -- the
#                    OMOP extract and the parsed RACING workbook
#   dataFolder       the CURRENT setting's derived data, and the
#   plotFolder       current setting's output. useSetting() moves
#   tableFolder      all three.
#
# Before useSetting() is called the current folders point at the
# root, so a script run on its own still works.
# ------------------------------------------------------------
rootDataFolder <- "./Data"
rootOutputFolder <- "./output"

dataFolder <- rootDataFolder
outputFolder <- rootOutputFolder
plotFolder <- file.path(outputFolder, "plot")
tableFolder <- file.path(outputFolder, "table")
modelFolder <- file.path(outputFolder, "model")

currentSetting <- NULL

for (d in c(rootDataFolder, rootOutputFolder)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

#' Point the output folders at one analysis setting.
#'
#' @param settingName  one of names(analysisConfig$settings) --
#'   "ascvd_ldl", "overallNew_lnRatio", ... -- or NULL for the root
#'   folders. A setting is a population crossed with an outcome.
#' @return the setting name, invisibly.
useSetting <- function(settingName = NULL) {

  if (is.null(settingName)) {
    dataFolder <<- rootDataFolder
    outputFolder <<- rootOutputFolder
  } else {
    dataFolder <<- file.path(rootDataFolder, settingName)
    outputFolder <<- file.path(rootOutputFolder, settingName)
  }

  plotFolder <<- file.path(outputFolder, "plot")
  tableFolder <<- file.path(outputFolder, "table")
  modelFolder <<- file.path(outputFolder, "model")
  currentSetting <<- settingName

  for (d in c(dataFolder, outputFolder, plotFolder, tableFolder, modelFolder)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  invisible(settingName)
}

# ------------------------------------------------------------
# 3. Generic helpers
# ------------------------------------------------------------
mseFun <- function(actual, predicted) {
  mean((actual - predicted)^2, na.rm = TRUE)
}

rmseFun <- function(actual, predicted) {
  sqrt(mseFun(actual, predicted))
}

maeFun <- function(actual, predicted) {
  mean(abs(actual - predicted), na.rm = TRUE)
}

mapeFun <- function(actual, predicted) {
  idx <- !is.na(actual) & !is.na(predicted) & actual != 0
  mean(abs((actual[idx] - predicted[idx]) / actual[idx])) * 100
}

r2Fun <- function(actual, predicted) {
  idx <- !is.na(actual) & !is.na(predicted)
  actual <- actual[idx]
  predicted <- predicted[idx]
  1 - sum((actual - predicted)^2) / sum((actual - mean(actual))^2)
}

# ------------------------------------------------------------
# Implausible laboratory values
#
# 261110 trimmed outliers with an iterative mean +- a*SD rule learned
# on the training set: training rows outside the bounds were DELETED
# and every other dataset was winsorized to them. Two things were
# wrong with that. The bounds were a property of this sample rather
# than of the assay, so they moved whenever the cohort moved; and
# deleting a training row for one implausible lab threw away that
# patient's outcome and every other covariate with it.
#
# 261207 uses the plausible range declared per lab in
# inst/settings/features.csv -- the same range the extraction already
# applies in inst/sql/CreateLabBaseline.sql -- and treats a value
# outside it
# as what it is: a recording error. The value becomes NA and is
# imputed with everything else. No row is deleted, and RACING and the
# RWD are judged against identical bounds because both read the same
# file.
# ------------------------------------------------------------

#' Plausible bounds per variable, from features.csv plus config.
#'
#' features.csv names the HbA1c column hba1c_percent while the model
#' calls it hba1c, so the lab name is mapped through `rename`.
#' Variables with no declared bound simply do not appear, and
#' applyPlausibleBounds() leaves them alone.
#'
#' @param extra  named list of c(lower = , upper = ), e.g. the BMI
#'   range in analysisConfig$extraPlausibleBounds. BMI is derived
#'   rather than assayed, so features.csv has no row for it.
readPlausibleBounds <- function(
    featuresFile = file.path("inst", "settings", "features.csv"),
    extra = NULL,
    rename = c(hba1c_percent = "hba1c")) {

  bounds <- list()

  if (file.exists(featuresFile)) {

    specs <- utils::read.csv(
      featuresFile, stringsAsFactors = FALSE, check.names = FALSE
    )

    needed <- c("covariate_name", "plausible_lower", "plausible_upper")
    if (all(needed %in% names(specs))) {

      for (i in seq_len(nrow(specs))) {

        nm <- trimws(as.character(specs$covariate_name[i]))
        if (nm %in% names(rename)) nm <- unname(rename[[nm]])

        lower <- suppressWarnings(as.numeric(specs$plausible_lower[i]))
        upper <- suppressWarnings(as.numeric(specs$plausible_upper[i]))

        if (is.na(lower) && is.na(upper)) next

        bounds[[nm]] <- c(
          lower = if (is.na(lower)) -Inf else lower,
          upper = if (is.na(upper)) Inf else upper
        )
      }
    } else {
      warning(
        "features.csv has no plausible_lower / plausible_upper columns; ",
        "only the bounds passed in `extra` will be applied."
      )
    }

  } else {
    warning("Not found: ", featuresFile, "; using `extra` bounds only.")
  }

  for (nm in names(extra)) {
    b <- extra[[nm]]
    bounds[[nm]] <- c(lower = unname(b[["lower"]]), upper = unname(b[["upper"]]))
  }

  bounds
}

#' Set values outside the plausible range to NA.
#'
#' Returns the data with an "implausible" attribute: one row per
#' variable with the count and the bounds, so 02 and 03 can write it
#' out instead of the change being invisible.
applyPlausibleBounds <- function(data, bounds, columns = NULL,
                                 label = "", verbose = TRUE) {

  if (is.null(columns)) columns <- names(bounds)
  columns <- intersect(columns, names(data))
  columns <- intersect(columns, names(bounds))

  rows <- list()

  for (col in columns) {

    b <- bounds[[col]]
    x <- data[[col]]

    if (!is.numeric(x)) {
      x <- suppressWarnings(as.numeric(x))
    }

    bad <- !is.na(x) & (x < b[["lower"]] | x > b[["upper"]])
    nBad <- sum(bad)

    if (nBad > 0) {
      x[bad] <- NA_real_
      if (verbose) {
        message(sprintf(
          "[%-16s] %s: %d value(s) outside [%s, %s] set to missing",
          col, label, nBad,
          format(b[["lower"]]), format(b[["upper"]])
        ))
      }
    }

    data[[col]] <- x

    rows[[col]] <- data.frame(
      dataset = label,
      variable = col,
      lower = b[["lower"]],
      upper = b[["upper"]],
      nImplausible = nBad,
      n = nrow(data),
      stringsAsFactors = FALSE
    )
  }

  attr(data, "implausible") <- if (length(rows) > 0) {
    do.call(rbind, rows)
  } else {
    NULL
  }

  data
}

#' Missingness of a set of columns, by arm and overall.
#'
#' Called BEFORE imputation so the table says how many values the
#' bagged-tree imputer actually invents. The RWD imputes its
#' predictors; RACING does not, so there the same table says how many
#' participants a predictor set will drop.
missingnessByArm <- function(data, columns, armVar = "W",
                             label = "", stage = "") {

  columns <- intersect(columns, names(data))
  if (length(columns) == 0) return(NULL)

  arms <- if (armVar %in% names(data)) {
    as.character(data[[armVar]])
  } else {
    rep("all", nrow(data))
  }

  groups <- c("Overall", sort(unique(stats::na.omit(arms))))
  rows <- list()

  for (g in groups) {
    idx <- if (identical(g, "Overall")) seq_len(nrow(data)) else which(arms == g)

    for (col in columns) {
      nMissing <- sum(is.na(data[[col]][idx]))
      rows[[length(rows) + 1]] <- data.frame(
        dataset = label,
        stage = stage,
        arm = g,
        variable = col,
        n = length(idx),
        nMissing = nMissing,
        percentMissing = if (length(idx) > 0) 100 * nMissing / length(idx) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }

  do.call(rbind, rows)
}

savePlot <- function(plotObject, fileName, width = 7, height = 6) {
  path <- file.path(plotFolder, paste0(fileName, ".pdf"))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(path, width = width, height = height)
  print(plotObject)
  grDevices::dev.off()
  message("Saved: ", path)
  invisible(path)
}

saveTable <- function(tableObject, fileName) {
  path <- file.path(tableFolder, paste0(fileName, ".csv"))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tableObject, path, row.names = FALSE)
  message("Saved: ", path)
  invisible(path)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# ------------------------------------------------------------
# Reproducible seeds for the cross-fitted nuisances
#
# 07.model_comparison.R is reproducible on its own because
# fitLearner() calls set.seed(config$modelSeed) before every fit. The
# one place left that cross-fits anything -- fitPropensityModel() in
# 07c, for the balancing score the matching uses -- used to inherit
# whatever RNG state the session happened to be in, so re-running 07c
# alone gave a different score and therefore different matched pairs
# from the same saved inputs.
#
# seedFor() turns a label into a seed, so a fit seeds itself from WHAT
# it is fitting rather than from when it ran:
#
#   seedFor("concordance", setting, dataset)
#
# Two consequences worth having. A script re-run on its own
# reproduces exactly, and adding or reordering a dataset does not move
# any other one's fold assignment -- which a single set.seed() at the
# top of the file could not promise.
#
# 08 and 09 draw no random numbers at all: 08 refits its adjusted
# within-group regressions with lm() and 09 is coxph and survfit, all
# deterministic. 07b became deterministic too when the cross-fitted
# AIPW nuisances were removed in 261207.
# ------------------------------------------------------------

#' Deterministic seed from a base seed and a set of labels.
#'
#' djb2 over the pasted labels, kept inside the positive range
#' set.seed() accepts. Only determinism is needed here, so the
#' collision behaviour of a small string hash is irrelevant: two
#' labels that collided would merely share a fold assignment.
seedFor <- function(..., base = 0L) {
  key <- paste(as.character(c(...)), collapse = "|")
  bytes <- as.integer(charToRaw(key))

  h <- 5381
  for (b in bytes) {
    h <- (h * 33 + b) %% 2147483647
  }

  as.integer((h + as.numeric(base %||% 0L)) %% 2147483647)
}

#' Standardised mean difference between two groups of one variable.
#'
#' Nothing in this study is matched or weighted, so this is how the
#' imbalance between arms is reported rather than removed: 02 writes
#' one SMD per predictor per arm pair, and the outcome model is what
#' has to absorb it. A factor gives the largest per-level difference,
#' which is the one a Table 1 would show.
standardisedMeanDifference <- function(x, group) {

  keep <- !is.na(x) & !is.na(group)
  x <- x[keep]
  group <- as.character(group[keep])

  levs <- unique(group)
  if (length(levs) != 2) return(NA_real_)

  if (is.factor(x) || is.character(x)) {
    cats <- sort(unique(as.character(x)))
    if (length(cats) < 2) return(NA_real_)
    # Multi-category SMD: the largest absolute per-level difference,
    # which is the one that would show up in a Table 1.
    return(max(vapply(cats, function(cc) {
      p1 <- mean(as.character(x)[group == levs[1]] == cc)
      p2 <- mean(as.character(x)[group == levs[2]] == cc)
      denom <- sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
      if (denom == 0) 0 else abs(p1 - p2) / denom
    }, numeric(1))))
  }

  x <- as.numeric(x)
  m1 <- mean(x[group == levs[1]])
  m2 <- mean(x[group == levs[2]])
  v1 <- stats::var(x[group == levs[1]])
  v2 <- stats::var(x[group == levs[2]])
  denom <- sqrt((v1 + v2) / 2)

  if (!is.finite(denom) || denom == 0) return(0)
  abs(m1 - m2) / denom
}
