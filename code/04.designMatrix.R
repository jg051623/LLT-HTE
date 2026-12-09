# ============================================================
# 04.designMatrix.R
# Build model matrices for a given predictor set.
#
# Two designs (requirement 2):
#   "linear" : numeric predictors enter as-is
#   "spline" : numeric predictors enter as a natural-spline basis
#              (knots learned on TRAIN only)
#
# Two matrix flavours:
#   covariate matrix X        - no treatment column.
#                               Used by the T-/X-/R-/DR-learners,
#                               which handle treatment internally.
#   S-learner matrix X_s      - treatment plus every treatment-by-
#                               covariate interaction.
#
# Columns are always aligned to the TRAIN column names, so a factor
# level that is absent in a validation set becomes an all-zero column
# instead of shifting every coefficient.
#
# 261110: the treatment is a factor with K levels rather than 0/1.
# `~ W * (covariates)` then expands to K-1 arm main effects and
# (K-1) x p arm-by-covariate interactions on its own, which is the
# S-learner of Dennis et al: one model, arm as a feature, every
# predictive factor interacted with arm. Nothing about the formula
# changes; only the levels of the factor do.
#
# The levels come from the caller and are stored in the spec, so
# every dataset -- train, internal validation, RACING -- is encoded
# against the same reference arm and the same column order.
# ============================================================

#' Learn natural-spline bases from the training data.
#'
#' Returns one entry per numeric variable with the knot positions, so
#' validation sets can be transformed with exactly the same basis.
learnSplineInfo <- function(train, numericVars, knotProbs) {
  info <- list()

  for (v in numericVars) {
    k <- stats::quantile(
      train[[v]],
      probs = knotProbs,
      na.rm = TRUE,
      names = FALSE
    )

    if (length(unique(k)) < 3) {
      # Not enough distinct values (e.g. a near-constant lab).
      # Fall back to a linear term for this variable only.
      message(
        "learnSplineInfo: too few distinct quantiles for '", v,
        "'; keeping it linear."
      )
      info[[v]] <- list(linearOnly = TRUE, columnNames = v)
      next
    }

    interiorKnots <- k[-c(1, length(k))]
    boundaryKnots <- k[c(1, length(k))]

    basis <- splines::ns(
      train[[v]],
      knots = interiorKnots,
      Boundary.knots = boundaryKnots
    )

    info[[v]] <- list(
      linearOnly = FALSE,
      knots = interiorKnots,
      boundaryKnots = boundaryKnots,
      columnNames = paste0(v, "_s", seq_len(ncol(basis)))
    )
  }

  info
}

#' Append the spline basis columns described by splineInfo.
addSplineColumns <- function(data, splineInfo) {
  for (v in names(splineInfo)) {
    info <- splineInfo[[v]]
    if (isTRUE(info$linearOnly)) next

    basis <- splines::ns(
      data[[v]],
      knots = info$knots,
      Boundary.knots = info$boundaryKnots
    )
    colnames(basis) <- info$columnNames
    data <- dplyr::bind_cols(data, tibble::as_tibble(basis))
  }
  data
}

#' Force a model matrix to have exactly referenceColumns, in order.
alignDesignMatrix <- function(X, referenceColumns) {
  absent <- setdiff(referenceColumns, colnames(X))
  extra <- setdiff(colnames(X), referenceColumns)

  if (length(absent) > 0) {
    zeros <- matrix(0, nrow = nrow(X), ncol = length(absent))
    colnames(zeros) <- absent
    X <- cbind(X, zeros)
  }

  if (length(extra) > 0) {
    X <- X[, setdiff(colnames(X), extra), drop = FALSE]
  }

  X[, referenceColumns, drop = FALSE]
}

#' Build the design specification for one predictor set and one design.
#'
#' @param train            training data frame
#' @param predictorSet     list(numeric = , category = )
#' @param design           "linear" or "spline"
#' @param treatmentVar     name of the treatment column
#' @param treatmentLevels  every arm code, REFERENCE FIRST. Taken
#'   from the training data when not given, which is only safe if
#'   every arm is present there.
buildDesignSpec <- function(train,
                            predictorSet,
                            design = c("linear", "spline"),
                            treatmentVar = "W",
                            treatmentLevels = NULL,
                            knotProbs = c(0.10, 0.50, 0.90)) {

  design <- match.arg(design)

  if (is.null(treatmentLevels)) {
    treatmentLevels <- if (is.factor(train[[treatmentVar]])) {
      levels(train[[treatmentVar]])
    } else {
      sort(unique(as.character(train[[treatmentVar]])))
    }
  }

  treatmentLevels <- as.character(treatmentLevels)

  if (length(treatmentLevels) < 2) {
    stop(
      "buildDesignSpec: the treatment has fewer than two levels (",
      paste(treatmentLevels, collapse = ", "), ")."
    )
  }

  absentInTrain <- setdiff(
    treatmentLevels, as.character(unique(train[[treatmentVar]]))
  )
  if (length(absentInTrain) > 0) {
    stop(
      "buildDesignSpec: no training rows for arm(s) ",
      paste(absentInTrain, collapse = ", "),
      ". An arm with no training data cannot get a coefficient, and ",
      "its counterfactual prediction would silently fall back to the ",
      "reference arm."
    )
  }

  numericVars <- predictorSet$numeric
  categoryVars <- predictorSet$category

  splineInfo <- if (identical(design, "spline") && length(numericVars) > 0) {
    learnSplineInfo(train, numericVars, knotProbs)
  } else {
    list()
  }

  # Terms representing the numeric predictors in this design.
  numericTerms <- if (identical(design, "spline")) {
    unlist(lapply(numericVars, function(v) {
      info <- splineInfo[[v]]
      if (is.null(info) || isTRUE(info$linearOnly)) v else info$columnNames
    }))
  } else {
    numericVars
  }

  covariateTerms <- c(categoryVars, numericTerms)

  if (length(covariateTerms) == 0) {
    stop("buildDesignSpec: the predictor set is empty.")
  }

  # X : covariates only.
  covariateFormula <- stats::as.formula(
    paste("~", paste(covariateTerms, collapse = " + "))
  )

  # X_s : treatment main effect + all treatment-by-covariate terms.
  # W*(a + b + c) expands to W + a + b + c + W:a + W:b + W:c.
  sFormula <- stats::as.formula(
    paste0(
      "~ ", treatmentVar,
      " * (", paste(covariateTerms, collapse = " + "), ")"
    )
  )

  trainAug <- addSplineColumns(train, splineInfo)

  # The treatment must be a factor carrying EVERY arm as a level, in
  # the same order everywhere, or model.matrix() produces different
  # interaction columns for different datasets.
  trainAug[[treatmentVar]] <- factor(
    as.character(trainAug[[treatmentVar]]),
    levels = treatmentLevels
  )

  XTrain <- stats::model.matrix(covariateFormula, data = trainAug)
  XTrain <- XTrain[, setdiff(colnames(XTrain), "(Intercept)"), drop = FALSE]

  XsTrain <- stats::model.matrix(sFormula, data = trainAug)
  XsTrain <- XsTrain[, setdiff(colnames(XsTrain), "(Intercept)"), drop = FALSE]

  if (nrow(XTrain) != nrow(train)) {
    stop(
      "model.matrix() dropped rows from train (",
      nrow(train), " -> ", nrow(XTrain),
      "). There are still missing predictor values."
    )
  }

  list(
    design = design,
    treatmentVar = treatmentVar,
    treatmentLevels = treatmentLevels,
    referenceLevel = treatmentLevels[1],
    numericVars = numericVars,
    categoryVars = categoryVars,
    covariateTerms = covariateTerms,
    splineInfo = splineInfo,
    covariateFormula = covariateFormula,
    sFormula = sFormula,
    xColumns = colnames(XTrain),
    xsColumns = colnames(XsTrain)
  )
}

#' Apply a design spec to any dataset.
#'
#' @param setTreatmentTo NULL (use the observed arm) or one arm code,
#'   which builds the counterfactual S-learner matrix "as if everyone
#'   had received that arm". This is how the four predicted 1-year
#'   LDL values per patient are produced.
#' @return list(X = covariate matrix, Xs = S-learner matrix)
applyDesignSpec <- function(data, spec, setTreatmentTo = NULL) {

  dataAug <- addSplineColumns(data, spec$splineInfo)

  levelsHere <- spec$treatmentLevels
  if (is.null(levelsHere)) {
    stop("applyDesignSpec: the design spec has no treatmentLevels.")
  }

  wValue <- if (is.null(setTreatmentTo)) {
    as.character(dataAug[[spec$treatmentVar]])
  } else {
    if (!as.character(setTreatmentTo) %in% levelsHere) {
      stop(
        "applyDesignSpec: '", setTreatmentTo,
        "' is not one of the arms this design was built on (",
        paste(levelsHere, collapse = ", "), ")."
      )
    }
    rep(as.character(setTreatmentTo), nrow(dataAug))
  }

  # An observed arm outside the training levels becomes NA here, and
  # model.matrix() would drop the row. Catch it with a message that
  # names the arm instead of a row-count mismatch further down.
  unknownArms <- setdiff(stats::na.omit(unique(wValue)), levelsHere)
  if (length(unknownArms) > 0) {
    stop(
      "applyDesignSpec: the data contain arm(s) the model was not ",
      "built on: ", paste(unknownArms, collapse = ", "),
      ". Known arms: ", paste(levelsHere, collapse = ", "), "."
    )
  }

  dataAug[[spec$treatmentVar]] <- factor(wValue, levels = levelsHere)

  X <- stats::model.matrix(spec$covariateFormula, data = dataAug)
  X <- alignDesignMatrix(X, spec$xColumns)

  Xs <- stats::model.matrix(spec$sFormula, data = dataAug)
  Xs <- alignDesignMatrix(Xs, spec$xsColumns)

  if (nrow(X) != nrow(data)) {
    stop(
      "model.matrix() dropped rows (", nrow(data), " -> ", nrow(X),
      "). Check for missing predictor values."
    )
  }

  list(X = X, Xs = Xs)
}
