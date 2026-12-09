# ============================================================
# tests/test_fourarm.R
#
# Exercises the four-arm machinery on synthetic data, with base R
# only: dplyr, glmnet and xgboost are not needed for any of it.
#
#   Rscript code/tests/test_fourarm.R      (from the project root)
#
# What is covered
#   - the arm registry helpers in 01.config.R
#   - buildDesignSpec / applyDesignSpec with a four-level treatment,
#     including the counterfactual "as if everyone got arm a" matrix
#   - that a model fitted on the S design recovers known arm effects
#     through those counterfactual matrices
#   - optimalArm / factualPrediction / predictedContrast
#   - matchOnScore, the 1:1 nearest-neighbour matcher in 07c
#
# What is NOT covered here: anything needing glmnet, xgboost, dplyr
# or the CDM extract. Those run on the analysis server.
# ============================================================

source("code/01.config.R")
source("code/04.designMatrix.R")

config <- analysisConfig
ok <- function(msg) cat("  ok  ", msg, "\n", sep = "")

# ------------------------------------------------------------
cat("\n### 1. Arm registry\n")
# ------------------------------------------------------------
lv <- armLevels(config)
stopifnot(length(lv) == 4)
stopifnot(lv[1] == config$armReference)
stopifnot(setequal(lv, names(config$arms)))
ok(paste("armLevels, reference first:", paste(lv, collapse = ", ")))

# Every population resolves to four cohort ids, every id is declared
# in CohortsToCreate.csv, and no id is shared between populations --
# a shared id would silently put the same episodes in two analyses.
cohorts <- read.csv(
  file.path("inst", "settings", "CohortsToCreate.csv"),
  stringsAsFactors = FALSE
)
declaredIds <- cohorts$cohortId[tolower(trimws(cohorts$cohortRole)) == "target"]

seen <- integer(0)
for (p in names(config$populations)) {
  ids <- armCohortIds(p, config)
  stopifnot(length(ids) == 4, !anyNA(ids))
  stopifnot(all(ids %in% declaredIds))
  stopifnot(length(intersect(ids, seen)) == 0)
  seen <- c(seen, unname(ids))
}
stopifnot(length(seen) == 16, !anyDuplicated(seen))
ok(paste(
  "16 distinct cohort ids across", length(config$populations),
  "populations, all declared in CohortsToCreate.csv"
))

newUserPops <- Filter(function(p) isNewUserPopulation(p, config),
                      names(config$populations))
stopifnot(length(newUserPops) == 2)
ok(paste("new-user populations:", paste(newUserPops, collapse = ", ")))

pairs <- armPairs(config)
stopifnot(length(pairs) == 6)
ok("six unordered arm pairs")

secondary <- secondaryArmPairs(config)
stopifnot(length(secondary) == 5)
primaryTag <- pairTag(config$benefitPair)
stopifnot(!primaryTag %in% vapply(secondary, pairTag, character(1)))
ok(paste("primary contrast", primaryTag, "excluded from the secondary set"))

stopifnot(all(config$racingArms %in% names(config$arms)))
stopifnot(setequal(unname(config$racingArmMap), config$racingArms))
ok("RACING arm map is consistent with the arm registry")

# ------------------------------------------------------------
cat("\n### 2. Four-arm design matrix\n")
# ------------------------------------------------------------
set.seed(11)
n <- 1200

train <- data.frame(
  W = factor(sample(lv, n, replace = TRUE), levels = lv),
  age = rnorm(n, 64, 9),
  ldl = rnorm(n, 110, 25),
  sex = factor(sample(c("0", "1"), n, replace = TRUE))
)

predictorSet <- list(numeric = c("age", "ldl"), category = "sex")

spec <- buildDesignSpec(
  train = train,
  predictorSet = predictorSet,
  design = "linear",
  treatmentVar = "W",
  treatmentLevels = lv
)

stopifnot(identical(spec$treatmentLevels, lv))
stopifnot(identical(spec$referenceLevel, config$armReference))

# 3 covariate terms (sex1, age, ldl) in X.
stopifnot(length(spec$xColumns) == 3)
# Xs: 3 arm dummies + 3 covariates + 3x3 interactions = 15.
stopifnot(length(spec$xsColumns) == 15)
ok(paste("Xs has", length(spec$xsColumns), "columns: 3 arm dummies + 3 covariates + 9 interactions"))

armDummies <- grep("^W", spec$xsColumns, value = TRUE)
armMainEffects <- setdiff(armDummies, grep(":", armDummies, value = TRUE))
stopifnot(length(armMainEffects) == 3)
stopifnot(!any(grepl(config$armReference, armMainEffects)))
ok("the reference arm has no dummy, the other three do")

# ------------------------------------------------------------
cat("\n### 3. Counterfactual design matrices\n")
# ------------------------------------------------------------
mats <- applyDesignSpec(train, spec)
stopifnot(nrow(mats$Xs) == n, nrow(mats$X) == n)

for (a in lv) {
  cf <- applyDesignSpec(train, spec, setTreatmentTo = a)$Xs
  stopifnot(identical(colnames(cf), spec$xsColumns))

  # Under "everyone on arm a" exactly one arm dummy is 1 everywhere
  # (none, for the reference arm).
  dummySums <- colSums(cf[, armMainEffects, drop = FALSE])
  expected <- ifelse(armMainEffects == paste0("W", a), n, 0)
  stopifnot(all(dummySums == expected))
}
ok("each counterfactual matrix sets exactly the right arm dummy")

# X must NOT depend on the arm: the T-learner reads its covariates
# from it and would otherwise see the treatment twice.
stopifnot(identical(
  applyDesignSpec(train, spec, setTreatmentTo = lv[1])$X,
  applyDesignSpec(train, spec, setTreatmentTo = lv[4])$X
))
ok("the covariate matrix X is free of the arm")

bad <- try(applyDesignSpec(train, spec, setTreatmentTo = "notAnArm"), silent = TRUE)
stopifnot(inherits(bad, "try-error"))
ok("an unknown arm is rejected rather than silently encoded")

trainMissingArm <- train[train$W != lv[4], , drop = FALSE]
bad2 <- try(
  buildDesignSpec(trainMissingArm, predictorSet, "linear", "W", lv),
  silent = TRUE
)
stopifnot(inherits(bad2, "try-error"))
ok("an arm with no training rows is rejected at build time")

# ------------------------------------------------------------
cat("\n### 4. A fitted model recovers known arm effects\n")
# ------------------------------------------------------------
# True 1-year LDL: a baseline, an arm effect, and one interaction
# (the high-intensity arms work better at high baseline LDL).
armEffect <- c(highMono = 0, modMono = 18, modEze = -6, highEze = -12)

trueLdl <- 70 +
  0.25 * (train$ldl - 110) +
  unname(armEffect[as.character(train$W)]) +
  ifelse(as.character(train$W) %in% c("highEze", "highMono"), -0.08, 0.08) *
    (train$ldl - 110) +
  rnorm(n, 0, 6)

fit <- lm(trueLdl ~ ., data = as.data.frame(mats$Xs))

predictArm <- function(a) {
  as.numeric(stats::predict(
    fit, newdata = as.data.frame(applyDesignSpec(train, spec, setTreatmentTo = a)$Xs)
  ))
}

armOutcomes <- vapply(lv, predictArm, numeric(n))
colnames(armOutcomes) <- lv

# Mean predicted contrast against the reference must track the truth.
for (a in setdiff(lv, "highMono")) {
  est <- mean(armOutcomes[, a] - armOutcomes[, "highMono"])
  truth <- unname(armEffect[a] - armEffect["highMono"])
  stopifnot(abs(est - truth) < 1.5)
  cat(sprintf("  %-9s estimated %+6.2f   true %+6.2f\n", a, est, truth))
}
ok("counterfactual predictions recover the simulated arm effects")

# The factual prediction has to equal the observed-arm column.
yHat <- factualPredictionLocal <- armOutcomes[
  cbind(seq_len(n), match(as.character(train$W), lv))
]
stopifnot(max(abs(yHat - as.numeric(stats::predict(fit)))) < 1e-8)
ok("the factual prediction equals the fitted value on the observed arm")

# ------------------------------------------------------------
cat("\n### 5. Optimal therapy and contrasts\n")
# ------------------------------------------------------------
source("code/06b.armMetrics.R")

best <- optimalArm(armOutcomes)
stopifnot(length(best) == n)
stopifnot(all(best %in% lv))

# The chosen arm must be the row minimum, every time.
chosen <- armOutcomes[cbind(seq_len(n), match(best, lv))]
stopifnot(max(abs(chosen - apply(armOutcomes, 1, min))) < 1e-10)
ok("optimalArm returns the arm with the lowest predicted LDL")

cat("  predicted optimal arm:\n")
print(round(100 * prop.table(table(best)), 1))

# Restricting to the RACING arms must only ever pick one of them.
bestRacing <- optimalArm(armOutcomes, restrictTo = config$racingArms)
stopifnot(all(bestRacing %in% config$racingArms))

# With two arms the rule and the sign of the contrast agree -- the
# property 09.survival.R relies on.
tauRacing <- predictedContrast(
  armOutcomes, control = "highMono", treated = "modEze"
)
stopifnot(all((tauRacing <= 0) == (bestRacing == "modEze")))
ok("on two arms, optimal therapy and the sign of tau are the same rule")

# ------------------------------------------------------------
cat("\n### 6. The 1:1 matcher used by 07c\n")
# ------------------------------------------------------------
src <- readLines("code/07c.optimalTherapy.R")
i0 <- grep("^matchOnScore <- function", src)[1]
i1 <- grep("^\\}", src); i1 <- i1[i1 > i0][1]
eval(parse(text = paste(src[i0:i1], collapse = "\n")))

set.seed(3)
score <- c(rnorm(400, 0.4, 1), rnorm(600, -0.3, 1))
isTreated <- c(rep(TRUE, 400), rep(FALSE, 600))

m <- matchOnScore(score, isTreated, caliperSd = 0.2)

stopifnot(!is.null(m), nrow(m) > 0)
stopifnot(all(isTreated[m$treatedRow]))
stopifnot(all(!isTreated[m$controlRow]))
stopifnot(all(m$distance <= 0.2 * sd(score) + 1e-12))
ok(sprintf("matched %d of %d, all within the caliper", nrow(m), sum(isTreated)))

# Every pick really is the nearest control.
controlScore <- score[!isTreated]
nearest <- vapply(
  m$treatedRow, function(i) min(abs(score[i] - controlScore)), numeric(1)
)
stopifnot(max(abs(nearest - m$distance)) < 1e-10)
ok("each match is the nearest available control")

smdBefore <- abs(mean(score[isTreated]) - mean(score[!isTreated])) /
  sqrt((var(score[isTreated]) + var(score[!isTreated])) / 2)
smdAfter <- abs(mean(score[m$treatedRow]) - mean(score[m$controlRow])) /
  sqrt((var(score[m$treatedRow]) + var(score[m$controlRow])) / 2)
cat(sprintf("  balance on the score: SMD %.3f -> %.3f\n", smdBefore, smdAfter))
stopifnot(smdAfter < smdBefore)
ok("matching improves balance on the score")

# ------------------------------------------------------------
cat("\n### 7. The Step 1 -> Step 2 bridge in 07b\n")
# ------------------------------------------------------------
# 07b takes the rows in two arms and recodes W to "0"/"1" for the
# HTE framework. applyDesignSpec() validates W against the four arm
# codes, so a covariate matrix built from a design spec has to be
# built BEFORE that recoding.
#
# 261207 removed both of 07b's own applyDesignSpec() calls along with
# the AIPW nuisances they fed, so that ordering trap is no longer
# reachable in the bridge. The property is still checked here, and
# the line-order check at the end of the section now asserts the
# simpler post-removal invariant: the bridge builds no design matrix
# at all.

pair <- config$benefitPair
sub <- train[as.character(train$W) %in% c(pair[["control"]], pair[["treated"]]), ]
subArm <- as.character(sub$W)

# Right order: arm codes still in place.
Xsub <- applyDesignSpec(sub, spec)$X
stopifnot(nrow(Xsub) == nrow(sub))
stopifnot(identical(colnames(Xsub), spec$xColumns))
stopifnot(!any(grepl("^W", colnames(Xsub))))
ok("the covariate matrix of a two-arm subset builds while W holds arm codes")

# Wrong order: W binarised first. This MUST fail, loudly.
subBinary <- sub
subBinary$W <- factor(
  ifelse(subArm == pair[["treated"]], "1", "0"), levels = c("0", "1")
)
failed <- inherits(try(applyDesignSpec(subBinary, spec), silent = TRUE), "try-error")
stopifnot(failed)
ok("a binarised W is rejected by the four-arm design spec, not silently encoded")

# tau read off the arm predictions keeps the subset's row order.
# The same lm stand-in as section 4; predictArmOutcomes() itself
# needs glmnet, which this test deliberately does without.
predictArmSub <- function(a) {
  as.numeric(stats::predict(
    fit, newdata = as.data.frame(applyDesignSpec(sub, spec, setTreatmentTo = a)$Xs)
  ))
}

armOutcomesSub <- vapply(lv, predictArmSub, numeric(nrow(sub)))
colnames(armOutcomesSub) <- lv

tauSub <- armOutcomesSub[, pair[["treated"]]] - armOutcomesSub[, pair[["control"]]]
stopifnot(length(tauSub) == nrow(sub), !anyNA(tauSub))
stopifnot(all((tauSub < 0) == (armOutcomesSub[, pair[["treated"]]] <
                                 armOutcomesSub[, pair[["control"]]])))
ok("tau has one value per subset row, negative when the treated arm is lower")

# A source check, because the real functions need glmnet and dplyr.
bridge <- readLines("code/07b.contrast.R")

# The bridge builds no design matrix any more, so no call can be on
# the wrong side of the 0/1 recoding. If one comes back, it must come
# back BEFORE the recoding -- so this also fails if someone adds one,
# which is the moment to re-read the note above.
applyLines <- grep("<- applyDesignSpec(", bridge, fixed = TRUE)
recodeLines <- grep("dplyr::if_else(", bridge, fixed = TRUE)

stopifnot(length(recodeLines) == 2)
stopifnot(length(applyLines) == 0)

# And the nuisance machinery really is gone, not merely unused.
stopifnot(!any(grepl("crossFitNuisance|aipwPseudoOutcome", bridge)))
stopifnot(!any(grepl(
  "crossFitNuisance|aipwPseudoOutcome|aipwAte",
  readLines("code/06.metrics.R")[-(1:62)]
)))
stopifnot(!any(grepl(
  "smoothCalibrationPlot|aipwPseudoOutcome",
  readLines("code/08.calibration.R")
)))
ok("the AIPW nuisance machinery is gone from 06, 07b and 08")
ok("07b.contrast.R builds no design matrix, so the 0/1 recoding order is moot")

# ------------------------------------------------------------
cat("\n### 8. Settings, outcomes and the predictor exclusions\n")
# ------------------------------------------------------------
# Every active setting resolves to a population and an outcome, and
# the outcome is what run_analysis.R writes into config$outcomeVar.
for (s in config$activeSettings) {
  spec <- config$settings[[s]]
  stopifnot(!is.null(config$populations[[spec$population]]))
  o <- settingOutcome(s, config)
  stopifnot(is.character(o$var), nzchar(o$var))
}
ok(paste(length(config$activeSettings), "active settings resolve to a population and an outcome"))

# Every outcome appears, and every population carries all of them.
outcomesUsed <- unique(vapply(
  config$settings[config$activeSettings], function(s) s$outcome, character(1)
))
stopifnot(setequal(outcomesUsed, names(config$outcomes)))
for (p in names(config$populations)) {
  got <- vapply(
    config$settings[settingsForPopulation(p, config)],
    function(s) s$outcome, character(1)
  )
  stopifnot(setequal(unname(got), names(config$outcomes)))
}
stopifnot(
  length(config$activeSettings) ==
    length(config$populations) * length(config$outcomes)
)
ok(paste0(
  length(config$outcomes), " outcomes (",
  paste(names(config$outcomes), collapse = ", "),
  ") run on every one of ", length(config$populations), " populations"
))

# The two ratio outcomes must be a matched pair: same scale, same
# sign convention, different denominators. If one of them stopped
# being a log ratio, outcomeEffectLabel() would put "mg/dL" on a plot
# of a log ratio and 08 would try to count patients below 55.
ratioOutcomes <- Filter(
  function(o) isTRUE(o$isLogRatio), config$outcomes
)
stopifnot(length(ratioOutcomes) == 2)
stopifnot(length(unique(vapply(ratioOutcomes, function(o) o$unit, character(1)))) == 1)
stopifnot(setequal(
  vapply(ratioOutcomes, function(o) o$baseline, character(1)),
  c("observed", "imputed")
))
# Distinct column names, or 02 would overwrite one with the other.
stopifnot(!anyDuplicated(vapply(config$outcomes, function(o) o$var, character(1))))
ok("the two ratio outcomes differ only in the baseline they divide by")

# A new-user setting must NOT fit priorStatin or priorEzetimibe:
# they are constant there, and a constant factor level in train
# would force every RACING participant with prior therapy to NA.
for (s in config$activeSettings) {
  pop <- config$settings[[s]]$population
  vars <- activePredictorVariables(s, config)
  hasPriorLlt <- any(c("priorStatin", "priorEzetimibe") %in% vars$category)

  if (isNewUserPopulation(pop, config)) {
    stopifnot(!hasPriorLlt)
  } else {
    stopifnot(hasPriorLlt)
  }
}
ok("prior-LLT predictors are dropped in every new-user setting and kept in every other")

# Dropping them must not empty a predictor set.
for (s in config$activeSettings) {
  sets <- resolvePredictorSets(s, config)
  stopifnot(length(sets) > 0)
  for (nm in names(sets)) {
    stopifnot(length(sets[[nm]]$numeric) + length(sets[[nm]]$category) > 0)
  }
}
ok("no predictor set is left empty by the exclusions")

# The label helper has to follow the setting, or a log-ratio plot
# gets an axis that says mg/dL.
units <- vapply(config$activeSettings, function(s) {
  currentOutcomeSpec(config, settingName = s)$unit
}, character(1))
stopifnot(length(unique(units)) == 2)
ok(paste("axis units follow the setting:", paste(unique(units), collapse = " / ")))

# ------------------------------------------------------------
cat("\n### 9. Plausible-range handling replaces the SD rule\n")
# ------------------------------------------------------------
src <- readLines("code/00.setup.R")
i <- grep("^readPlausibleBounds <- function", src)[1]
stopifnot(!is.na(i))
eval(parse(text = paste(src[i:length(src)], collapse = "\n")), envir = globalenv())

bounds <- readPlausibleBounds(extra = config$extraPlausibleBounds)
stopifnot(all(c("ldl", "hdl", "tg") %in% names(bounds)))
stopifnot(bounds$ldl[["lower"]] < bounds$ldl[["upper"]])
ok(paste("bounds read for", length(bounds), "variables from features.csv"))

demo <- data.frame(
  W = c("a", "a", "b", "b"),
  ldl = c(50, 9999, 120, NA),
  hdl = c(40, 45, -5, 60)
)
out <- applyPlausibleBounds(demo, bounds, label = "test", verbose = FALSE)

# Out of range becomes NA; nothing is deleted and nothing is clipped.
stopifnot(nrow(out) == nrow(demo))
stopifnot(is.na(out$ldl[2]), is.na(out$hdl[3]))
stopifnot(identical(out$ldl[1], 50), identical(out$hdl[4], 60))
ok("implausible values become NA, rows are kept, in-range values are untouched")

tab <- attr(out, "implausible")
stopifnot(sum(tab$nImplausible) == 2)
ok("the implausible count is reported rather than silent")

miss <- missingnessByArm(out, c("ldl", "hdl"), label = "test", stage = "before")
stopifnot("Overall" %in% miss$arm, all(c("a", "b") %in% miss$arm))
stopifnot(miss$nMissing[miss$arm == "Overall" & miss$variable == "ldl"] == 2)
ok("missingness is reported per arm and overall, before imputation")

# The 261110 SD machinery must be gone, not merely unused.
stopifnot(!any(grepl("removeOutliersIterative|winsorizeToBounds", src)))
ok("the train-derived SD outlier rule is gone from 00.setup.R")

cat("\nALL FOUR-ARM TESTS PASSED\n")
