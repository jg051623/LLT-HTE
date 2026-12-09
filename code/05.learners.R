# ============================================================
# 05.learners.R
#
# Step 1: models that predict 1-year LDL under EACH treatment arm.
#
# Two meta-learners, as the design asks:
#
#   slearner  one model on every patient, with the arm as a feature
#             and every predictor interacted with the arm. This is
#             the Dennis et al five-drug-class construction: the
#             predictive factors interact with the received class.
#
#   tlearner  one model per arm, fitted on that arm's patients only.
#             K models for K arms.
#
# Base learners (engines): ridge, lasso (glmnet) and boost (xgboost).
#
# The common interface is
#
#   fitLearner(spec, train, designSpec, config)   -> fit
#   predictArmOutcomes(fit, data)                 -> n x K matrix
#
# predictArmOutcomes() is the only thing anything downstream needs:
# one predicted 1-year LDL per patient per arm, columns named by arm
# code. Every contrast, the optimal-therapy rule, and the factual
# prediction used to score the model are read off that matrix.
#
# There is no propensity in Step 1 -- it is a pure prediction
# problem. One appears at the bottom of this file, used only by
# 07b.contrast.R when a binary contrast is handed to the 261106 HTE
# framework.
# ============================================================

glmnetAlpha <- function(engine) {
  switch(
    engine,
    ridge = 0,
    lasso = 1,
    stop("Unsupported glmnet engine: ", engine)
  )
}

makeFoldId <- function(n, kFolds) {
  sample(rep(seq_len(kFolds), length.out = n))
}

hasXgb <- function() requireNamespace("xgboost", quietly = TRUE)

# ============================================================
# xgboost helper
#
# A small random search over the usual knobs, scored by
# cross-validated RMSE, then one final fit at the chosen number of
# rounds. config$boostSearchRounds controls how many candidates are
# tried; it is deliberately modest because this runs once per arm
# per learner per predictor set per setting.
# ============================================================
fitXgb <- function(X, y, kFolds = 5, searchRounds = 20, seed = 1) {

  if (!hasXgb()) {
    stop("The boost engine needs the xgboost package.")
  }

  set.seed(seed)

  X <- as.matrix(X)
  dtrain <- xgboost::xgb.DMatrix(data = X, label = as.numeric(y))

  grid <- data.frame(
    maxDepth = sample(2:6, searchRounds, replace = TRUE),
    eta = sample(c(0.01, 0.03, 0.05, 0.1), searchRounds, replace = TRUE),
    subsample = sample(c(0.6, 0.8, 1.0), searchRounds, replace = TRUE),
    colsample = sample(c(0.6, 0.8, 1.0), searchRounds, replace = TRUE)
  )
  grid <- grid[!duplicated(grid), , drop = FALSE]

  best <- NULL

  for (i in seq_len(nrow(grid))) {

    params <- list(
      objective = "reg:squarederror",
      max_depth = grid$maxDepth[i],
      eta = grid$eta[i],
      subsample = grid$subsample[i],
      colsample_bytree = grid$colsample[i]
    )

    cv <- try(
      xgboost::xgb.cv(
        params = params,
        data = dtrain,
        nrounds = 500,
        nfold = kFolds,
        early_stopping_rounds = 20,
        verbose = 0
      ),
      silent = TRUE
    )

    if (inherits(cv, "try-error")) next

    # xgb.cv returns the log as a data.table. Coercing it and pulling
    # the column by name avoids data.table's non-standard evaluation,
    # which behaves differently inside and outside a package
    # namespace -- the trap documented in rlearner/R/cvboost.R.
    log <- as.data.frame(cv$evaluation_log)
    rmseColumn <- grep("^test.*mean$", names(log), value = TRUE)[1]
    if (is.na(rmseColumn)) next

    bestIter <- cv$best_iteration
    if (is.null(bestIter) || !is.finite(bestIter)) {
      bestIter <- which.min(log[[rmseColumn]])
    }
    score <- log[[rmseColumn]][bestIter]

    if (is.null(best) || score < best$score) {
      best <- list(score = score, params = params, nrounds = bestIter)
    }
  }

  if (is.null(best)) {
    stop("Every xgboost candidate failed.")
  }

  fit <- xgboost::xgb.train(
    params = best$params,
    data = dtrain,
    nrounds = best$nrounds,
    verbose = 0
  )

  list(
    booster = fit,
    params = best$params,
    nrounds = best$nrounds,
    cvRmse = best$score,
    featureNames = colnames(X)
  )
}

predictXgb <- function(xgbFit, newX) {
  newX <- as.matrix(newX)
  # xgboost matches features on name, so the matrix has to carry the
  # training names in the training order.
  newX <- newX[, xgbFit$featureNames, drop = FALSE]
  as.numeric(stats::predict(xgbFit$booster, newX))
}

# ============================================================
# S-learner
#
# One model on the full training set, fitted to the S design matrix
# (arm main effects + arm-by-covariate interactions). The predicted
# outcome under arm a comes from rebuilding that matrix with the arm
# column forced to a.
# ============================================================
fitSLearner <- function(Xs, y, engine, kFolds, config) {

  if (identical(engine, "boost")) {
    return(list(
      type = "slearner_boost",
      fit = fitXgb(
        Xs, y,
        kFolds = kFolds,
        searchRounds = config$boostSearchRounds,
        seed = config$modelSeed
      ),
      engine = engine
    ))
  }

  alpha <- glmnetAlpha(engine)
  foldId <- makeFoldId(length(y), kFolds)

  list(
    type = "slearner_glmnet",
    fit = glmnet::cv.glmnet(Xs, y, foldid = foldId, alpha = alpha),
    engine = engine
  )
}

# ============================================================
# T-learner
#
# One model per arm. An arm with too few rows makes the whole
# T-learner unusable rather than just that arm: without a model for
# an arm there is no prediction for it, and the optimal-therapy rule
# would then quietly choose among a subset of the arms. So this
# stops, and 07 records the learner as failed for that setting.
# ============================================================
fitTLearner <- function(X, w, y, engine, kFolds, config, armCodes) {

  w <- as.character(w)
  fits <- list()

  minArm <- config$minArmTrainSize
  if (is.null(minArm)) minArm <- 2 * kFolds
  minArm <- max(minArm, 2 * kFolds)

  armCounts <- vapply(armCodes, function(a) sum(w == a), integer(1))

  tooSmall <- armCounts[armCounts < minArm]
  if (length(tooSmall) > 0) {
    stop(
      "T-learner: arm(s) below the minimum training size (", minArm, "): ",
      paste(paste0(names(tooSmall), " n=", tooSmall), collapse = ", "),
      ". A T-learner cannot predict for an arm it was never fitted on."
    )
  }

  for (a in armCodes) {

    idx <- which(w == a)

    fits[[a]] <- if (identical(engine, "boost")) {
      fitXgb(
        X[idx, , drop = FALSE], y[idx],
        kFolds = kFolds,
        searchRounds = config$boostSearchRounds,
        seed = config$modelSeed
      )
    } else {
      glmnet::cv.glmnet(
        X[idx, , drop = FALSE], y[idx],
        foldid = makeFoldId(length(idx), kFolds),
        alpha = glmnetAlpha(engine)
      )
    }
  }

  list(
    type = if (identical(engine, "boost")) {
      "tlearner_boost"
    } else {
      "tlearner_glmnet"
    },
    fits = fits,
    engine = engine,
    armCounts = armCounts
  )
}

# ============================================================
# Dispatcher
# ============================================================

#' Fit one learner.
#'
#' @param spec        one entry of learnerRegistry
#' @param train       training data frame
#' @param designSpec  from buildDesignSpec()
#' @param config      analysisConfig
fitLearner <- function(spec, train, designSpec, config) {

  treatmentVar <- designSpec$treatmentVar
  armCodes <- designSpec$treatmentLevels

  y <- as.numeric(train[[config$outcomeVar]])
  w <- as.character(train[[treatmentVar]])

  mats <- applyDesignSpec(train, designSpec)

  kFolds <- config$kFolds

  set.seed(config$modelSeed)

  fit <- switch(
    spec$family,

    slearner = fitSLearner(mats$Xs, y, spec$engine, kFolds, config),

    tlearner = fitTLearner(
      mats$X, w, y, spec$engine, kFolds, config, armCodes
    ),

    stop(
      "Unsupported learner family '", spec$family,
      "'. 261110 fits S- and T-learners only."
    )
  )

  fit$family <- spec$family
  fit$engine <- spec$engine
  fit$design <- spec$design
  fit$designSpec <- designSpec
  fit$armCodes <- armCodes
  fit
}

# ============================================================
# Prediction: one 1-year LDL per patient per arm
#
# Returns an n x K numeric matrix with the arm codes as column
# names, in designSpec$treatmentLevels order (reference arm first).
# ============================================================
predictArmOutcomes <- function(fit, data) {

  spec <- fit$designSpec
  armCodes <- spec$treatmentLevels

  out <- matrix(
    NA_real_,
    nrow = nrow(data),
    ncol = length(armCodes),
    dimnames = list(NULL, armCodes)
  )

  if (fit$type %in% c("slearner_glmnet", "slearner_boost")) {

    for (a in armCodes) {
      XsA <- applyDesignSpec(data, spec, setTreatmentTo = a)$Xs
      out[, a] <- if (identical(fit$type, "slearner_glmnet")) {
        as.numeric(stats::predict(fit$fit, newx = XsA, s = "lambda.min"))
      } else {
        predictXgb(fit$fit, XsA)
      }
    }

  } else if (fit$type %in% c("tlearner_glmnet", "tlearner_boost")) {

    X <- applyDesignSpec(data, spec)$X

    for (a in armCodes) {
      armFit <- fit$fits[[a]]
      if (is.null(armFit)) {
        stop("predictArmOutcomes: no fitted model for arm '", a, "'.")
      }
      out[, a] <- if (identical(fit$type, "tlearner_glmnet")) {
        as.numeric(stats::predict(armFit, newx = X, s = "lambda.min"))
      } else {
        predictXgb(armFit, X)
      }
    }

  } else {
    stop("predictArmOutcomes: unknown fit type ", fit$type)
  }

  out
}

#' The prediction for the arm each patient actually received.
#'
#' This is the factual prediction, and the only one that can be
#' checked against an observed outcome. Step 1 is scored on it.
factualPrediction <- function(armOutcomes, w) {

  w <- as.character(w)
  armCodes <- colnames(armOutcomes)

  unknown <- setdiff(unique(w), armCodes)
  if (length(unknown) > 0) {
    stop(
      "factualPrediction: observed arm(s) with no prediction column: ",
      paste(unknown, collapse = ", ")
    )
  }

  armOutcomes[cbind(seq_along(w), match(w, armCodes))]
}

# ============================================================
# Propensity, not part of Step 1
#
# The only caller is 07c.optimalTherapy.R, which needs P(concordant |
# X) as the balancing score it matches on. It pairs patients and
# never weights an outcome, which is why it survived the removal of
# the AIPW nuisances in 261207 -- see the note at the top of
# 06.metrics.R.
#
# @param seed  fold-assignment seed, built with seedFor() at the call
#   site, so that 07c re-run on its own reproduces the same
#   cross-fitted score and therefore the same matched pairs. NULL
#   keeps whatever RNG state the session is in.
# ============================================================
fitPropensityModel <- function(X, w, alpha = 1, kFolds = 5,
                               trim = c(0.05, 0.95),
                               seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  # Via as.character(): a factor would otherwise come back as the
  # level codes 1/2 rather than 0/1, which is silent -- glmnet
  # accepts it and the "treated" group becomes whichever level sorts
  # second. W is a factor nearly everywhere in this project.
  w <- as.numeric(as.character(w))

  wValues <- sort(unique(stats::na.omit(w)))
  if (!all(wValues %in% c(0, 1))) {
    stop(
      "fitPropensityModel: the exposure must be 0/1, got ",
      paste(wValues, collapse = ", "), "."
    )
  }
  foldId <- makeFoldId(length(w), kFolds)

  fit <- glmnet::cv.glmnet(
    X, w, family = "binomial", foldid = foldId, alpha = alpha
  )

  pHatCv <- rep(NA_real_, length(w))

  for (k in seq_len(kFolds)) {
    heldOut <- which(foldId == k)
    inFold <- setdiff(seq_along(w), heldOut)

    foldFit <- glmnet::cv.glmnet(
      X[inFold, , drop = FALSE], w[inFold],
      family = "binomial",
      foldid = makeFoldId(length(inFold), kFolds),
      alpha = alpha
    )

    pHatCv[heldOut] <- as.numeric(stats::predict(
      foldFit, newx = X[heldOut, , drop = FALSE],
      s = "lambda.min", type = "response"
    ))
  }

  pHatCv <- pmin(pmax(pHatCv, trim[1]), trim[2])

  list(fit = fit, pHatCv = pHatCv, trim = trim, alpha = alpha)
}

predictPropensity <- function(psFit, newX) {
  p <- as.numeric(stats::predict(
    psFit$fit, newx = newX, s = "lambda.min", type = "response"
  ))
  pmin(pmax(p, psFit$trim[1]), psFit$trim[2])
}
