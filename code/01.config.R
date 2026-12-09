# ============================================================
# 01.config.R
#
# The 261207 design, in one place.
#
# Step 1  A model that predicts the 1-year LDL response under EACH of
#         four treatment arms, following Dennis et al, Lancet 2025.
#         Meta-learners: S (one model, arm as a feature, arm-by-
#         covariate interactions) and T (one model per arm).
#
# Step 2  The HTE framework of 261106 (08.calibration.R and
#         09.survival.R), used UNCHANGED. 07b.contrast.R is the only
#         bridge.
#
# What changed from 261110
#
#  1. FOUR cohort sets instead of two. Each arm now has a plain and
#     an ASCVD cohort in both a prevalent-user and a NEW-USER
#     flavour. The new-user cohorts require no lipid-lowering
#     therapy in the 365 days before index, identically in every arm.
#
#     261110 compared arms whose cohort definitions were NOT
#     symmetric: the monotherapy arms excluded prior statin of the
#     same intensity while the ezetimibe arms did not, so
#     high-intensity monotherapy had 0.0% prior high-intensity
#     statin and high + ezetimibe had 45.5%. The arm contrast was
#     therefore a treatment-history contrast, and the model learned
#     that adding ezetimibe to a high-intensity statin RAISES 1-year
#     LDL by 14 mg/dL. The new-user cohorts are the fix; the
#     prevalent-user cohorts are kept as a wider-population
#     sensitivity analysis and must be read with that in mind.
#
#  2. priorStatin is BINARY (any statin in day -365 to -1), not an
#     intensity ordinal. The ordinal was partly a deterministic
#     function of the arm and left an empty cell in the reference
#     arm; the binary version has no empty cell and is the part of
#     the variable that actually harmonizes with the RACING
#     Base_Statin column. priorEzetimibe is binary over the same
#     window.
#
#     In the NEW-USER settings both are constant by construction and
#     are dropped from the predictors -- see excludePredictors.
#
#  3. THREE outcomes, each with its own model:
#       ldl             the 1-year LDL itself
#       lnRatio         log(1-year LDL / baseline LDL), the relative
#                       change, which matches how statins and
#                       ezetimibe actually work (a proportional
#                       reduction). Observed baseline only, so a
#                       patient with no baseline lipid panel drops.
#       lnRatioImputed  the same ratio over an IMPUTED baseline, so
#                       that patient is kept. Run as its own setting
#                       beside lnRatio, because the two trade a
#                       complete-case selection against a partly
#                       synthetic outcome and neither is obviously
#                       right -- see the outcomes block below.
#
#  4. Laboratory values outside the plausible range in features.csv
#     are set to MISSING and imputed, instead of being trimmed with
#     a train-derived SD rule.
#
# There is no propensity-score matching anywhere. 02 reports the
# standardised mean difference of every predictor for every arm pair.
# ============================================================

analysisConfig <- list(

  # ----------------------------------------------------------
  # Treatment arms
  #
  # Codes are character, not 0-3: an arm is a label, and arithmetic
  # on it is always a bug.
  #
  # Four cohort fields per arm, matching CohortsToCreate.csv:
  #
  #   cohortAscvd         ASCVD, prevalent user
  #   cohortAll           plain, prevalent user
  #   cohortAscvdNewUser  ASCVD, no LLT in the prior 365 days
  #   cohortAllNewUser    plain, no LLT in the prior 365 days
  # ----------------------------------------------------------
  arms = list(
    modMono = list(
      label = "Moderate-intensity statin monotherapy",
      short = "Moderate mono",
      cohortAscvd        = 1925,
      cohortAll          = 1924,
      cohortAscvdNewUser = 1926,
      cohortAllNewUser   = 1927
    ),
    modEze = list(
      label = "Moderate-intensity statin + ezetimibe",
      short = "Moderate + eze",
      cohortAscvd        = 1855,
      cohortAll          = 1856,
      cohortAscvdNewUser = 1920,
      cohortAllNewUser   = 1921
    ),
    highMono = list(
      label = "High-intensity statin monotherapy",
      short = "High mono",
      cohortAscvd        = 1916,
      cohortAll          = 1917,
      cohortAscvdNewUser = 1918,
      cohortAllNewUser   = 1919
    ),
    highEze = list(
      label = "High-intensity statin + ezetimibe",
      short = "High + eze",
      cohortAscvd        = 1913,
      cohortAll          = 1912,
      cohortAscvdNewUser = 1922,
      cohortAllNewUser   = 1923
    )
  ),

  # Reference level of the treatment factor. Every S-learner
  # coefficient and every T-learner contrast is read against it.
  # High-intensity statin monotherapy is the guideline default.
  armReference = "highMono",

  treatmentVar = "W",

  # Set per setting by run_analysis.R from that setting's outcome.
  # Downstream scripts read config$outcomeVar after the setting has
  # been selected, so they never need to know about the outcome
  # registry below.
  outcomeVar = "ldlAt1Year",

  # on_treatment or itt
  estimand = "on_treatment",

  # ----------------------------------------------------------
  # The three outcomes
  #
  # ldl      the 1-year LDL in mg/dL. Lower is better, so the arm
  #          with the lowest prediction is the optimal arm.
  #
  # lnRatio  log(1-year LDL / baseline LDL). Statin and ezetimibe
  #          efficacy is multiplicative -- a percentage reduction --
  #          so this is the scale the pharmacology lives on, and it
  #          removes the part of a between-arm difference that is
  #          only a difference in starting LDL. Lower (more
  #          negative) is still better, so no sign convention
  #          downstream changes.
  #
  #          The DENOMINATOR is the OBSERVED baseline LDL. A patient
  #          whose baseline LDL was missing, or outside the plausible
  #          range, has no lnRatio and drops out.
  #
  # lnRatioImputed
  #          The same log ratio, with the denominator taken from the
  #          baseline LDL *after* bagged-tree imputation -- so the
  #          patients the line above drops are kept, with an invented
  #          denominator.
  #
  #          Why both, as separate analyses rather than one choice:
  #          they trade two different biases against each other and
  #          neither is obviously right.
  #
  #            lnRatio         is a complete-case analysis of the
  #                            denominator. Unbiased if baseline LDL
  #                            is missing at random, smaller n, and
  #                            the population is "patients who had a
  #                            baseline lipid panel" -- which is not
  #                            a random subset of the cohort.
  #
  #            lnRatioImputed  keeps the whole cohort, at the cost of
  #                            an outcome that is partly synthetic.
  #                            The error in an imputed denominator
  #                            propagates straight into the outcome,
  #                            so for those patients the outcome is
  #                            the true log ratio plus imputation
  #                            noise. That noise is independent of
  #                            the arm, so it does not bias a
  #                            contrast -- it dilutes one: residual
  #                            variance goes up, the predictable part
  #                            of the response goes down as a share
  #                            of it, and an estimated arm effect is
  #                            attenuated towards zero.
  #
  #          Two consequences for reading the output. rmseOwn is on
  #          the outcome's scale, so the lnRatioImputed settings will
  #          show a LARGER rmseOwn than the lnRatio ones for reasons
  #          that have nothing to do with the model -- never rank a
  #          model across those two settings. And r2Own falls for the
  #          same reason, because the denominator it divides by is the
  #          inflated variance.
  #
  #          What makes the second one defensible at all is that the
  #          imputer never sees an outcome: 02 fits it on
  #          train[predictorBase], and ldlAt1Year is not in there. So
  #          the invented denominator is a function of the other
  #          covariates only, not of the outcome it goes on to help
  #          define. Read the two side by side; if they disagree, the
  #          disagreement IS the finding about baseline missingness.
  #
  #          The `baseline` field below is what 02 reads to decide
  #          which denominator to build, so adding a third variant is
  #          a change here and in 02's section 9b alone.
  # ----------------------------------------------------------
  # benefitCutPoint is PER OUTCOME, because the outcomes are on
  # different scales and a single number cannot mean the same thing on
  # all of them. tau is a difference in mg/dL under `ldl` and a
  # difference of log ratios under the two ratio outcomes, so a
  # pragmatic threshold of -5 would be a 5 mg/dL benefit on one and an
  # 0.7% relative reduction -- exp(-5) -- on the others.
  # 09.survival.R splits RACING into HPB and LPB on this number, so
  # getting it wrong does not error, it just puts almost everyone on
  # one side.
  #
  # 0 means "any predicted benefit at all". A pragmatic threshold is a
  # NEGATIVE number here, because lower is better on both scales:
  # tau <= -5 on the mg/dL outcome is "predicted to reach an LDL at
  # least 5 mg/dL lower on the combination", and tau <= log(0.95) on
  # the log-ratio outcome is "predicted to achieve at least a 5%
  # greater relative reduction".
  outcomes = list(
    ldl = list(
      label = "1-year LDL (mg/dL)",
      var = "ldlAt1Year",
      unit = "mg/dL",
      shortLabel = "1-year LDL",
      isLogRatio = FALSE,
      benefitCutPoint = 0,
      benefitCutPointsExtra = numeric(0)
    ),
    lnRatio = list(
      label = "log(1-year LDL / baseline LDL), observed baseline",
      var = "lnLdlRatio",
      unit = "log ratio",
      shortLabel = "log LDL ratio",
      isLogRatio = TRUE,
      baseline = "observed",
      benefitCutPoint = 0,
      benefitCutPointsExtra = numeric(0)
    ),
    lnRatioImputed = list(
      label = "log(1-year LDL / baseline LDL), imputed baseline",
      var = "lnLdlRatioImputed",
      unit = "log ratio",
      shortLabel = "log LDL ratio (imputed baseline)",
      isLogRatio = TRUE,
      baseline = "imputed",
      benefitCutPoint = 0,
      benefitCutPointsExtra = numeric(0)
    )
  ),

  # ----------------------------------------------------------
  # Populations
  #
  # The with-ASCVD cohort definitions are the plain ones plus one
  # extra inclusion rule (an ASCVD diagnosis or procedure in the 365
  # days before index). There is no ASCVD *exclusion* anywhere, so
  # the plain cohorts contain the ASCVD ones.
  #
  # newUser = TRUE marks the populations whose cohorts require no
  # lipid-lowering therapy in the 365 days before index. There
  # priorStatin and priorEzetimibe are 0 for everyone and carry no
  # information.
  # ----------------------------------------------------------
  populations = list(
    ascvd = list(
      label = "ASCVD subgroup, prevalent user",
      cohortField = "cohortAscvd",
      newUser = FALSE
    ),
    all = list(
      label = "Overall cohort, prevalent user",
      cohortField = "cohortAll",
      newUser = FALSE
    ),
    ascvdNewUser = list(
      label = "ASCVD subgroup, new user of lipid-lowering therapy",
      cohortField = "cohortAscvdNewUser",
      newUser = TRUE
    ),
    allNewUser = list(
      label = "Overall cohort, new user of lipid-lowering therapy",
      cohortField = "cohortAllNewUser",
      newUser = TRUE
    )
  ),

  # ----------------------------------------------------------
  # Settings = population x outcome
  #
  # Each setting is an independent end-to-end analysis with its own
  # output folder, so the outcomes never share a model, a table or a
  # figure. Nothing is pooled across settings.
  #
  # Four populations x three outcomes = twelve. The two ratio outcomes
  # of one population differ ONLY in whether the denominator may be
  # imputed, so their row counts are the comparison: lnRatio runs on
  # the patients with an observed baseline LDL, lnRatioImputed on all
  # of them. rwd_population_counts.csv in each folder reports both.
  #
  # excludePredictors is applied to whatever predictor sets the
  # setting uses: in the new-user settings priorStatin and
  # priorEzetimibe are constant, so they are removed rather than
  # left in to be silently dropped by model.matrix() -- and, more
  # importantly, rather than being left to force every RACING
  # patient with prior therapy to NA when 03 aligns factor levels.
  # ----------------------------------------------------------
  settings = list(
    ascvd_ldl = list(
      label = "ASCVD, prevalent user - 1-year LDL",
      population = "ascvd", outcome = "ldl"
    ),
    ascvd_lnRatio = list(
      label = "ASCVD, prevalent user - log LDL ratio (observed baseline)",
      population = "ascvd", outcome = "lnRatio"
    ),
    ascvd_lnRatioImp = list(
      label = "ASCVD, prevalent user - log LDL ratio (imputed baseline)",
      population = "ascvd", outcome = "lnRatioImputed"
    ),
    overall_ldl = list(
      label = "Overall, prevalent user - 1-year LDL",
      population = "all", outcome = "ldl"
    ),
    overall_lnRatio = list(
      label = "Overall, prevalent user - log LDL ratio (observed baseline)",
      population = "all", outcome = "lnRatio"
    ),
    overall_lnRatioImp = list(
      label = "Overall, prevalent user - log LDL ratio (imputed baseline)",
      population = "all", outcome = "lnRatioImputed"
    ),
    ascvdNew_ldl = list(
      label = "ASCVD, new user - 1-year LDL",
      population = "ascvdNewUser", outcome = "ldl",
      excludePredictors = c("priorStatin", "priorEzetimibe")
    ),
    ascvdNew_lnRatio = list(
      label = "ASCVD, new user - log LDL ratio (observed baseline)",
      population = "ascvdNewUser", outcome = "lnRatio",
      excludePredictors = c("priorStatin", "priorEzetimibe")
    ),
    ascvdNew_lnRatioImp = list(
      label = "ASCVD, new user - log LDL ratio (imputed baseline)",
      population = "ascvdNewUser", outcome = "lnRatioImputed",
      excludePredictors = c("priorStatin", "priorEzetimibe")
    ),
    overallNew_ldl = list(
      label = "Overall, new user - 1-year LDL",
      population = "allNewUser", outcome = "ldl",
      excludePredictors = c("priorStatin", "priorEzetimibe")
    ),
    overallNew_lnRatio = list(
      label = "Overall, new user - log LDL ratio (observed baseline)",
      population = "allNewUser", outcome = "lnRatio",
      excludePredictors = c("priorStatin", "priorEzetimibe")
    ),
    overallNew_lnRatioImp = list(
      label = "Overall, new user - log LDL ratio (imputed baseline)",
      population = "allNewUser", outcome = "lnRatioImputed",
      excludePredictors = c("priorStatin", "priorEzetimibe")
    )
  ),

  activeSettings = c(
    "ascvd_ldl", "ascvd_lnRatio", "ascvd_lnRatioImp",
    "overall_ldl", "overall_lnRatio", "overall_lnRatioImp",
    "ascvdNew_ldl", "ascvdNew_lnRatio", "ascvdNew_lnRatioImp",
    "overallNew_ldl", "overallNew_lnRatio", "overallNew_lnRatioImp"
  ),

  # ----------------------------------------------------------
  # Train / internal-validation split (patient level)
  #
  # Drawn ONCE over the union of every arm cohort of every
  # population, so a patient is on the same side of the split in
  # every setting. The populations overlap heavily -- the new-user
  # cohorts are subsets of the prevalent-user ones and the ASCVD
  # cohorts are subsets of the plain ones -- so independent draws
  # would routinely put the same patient in one setting's training
  # set and another's validation set.
  # ----------------------------------------------------------
  trainFraction = 0.6,
  splitSeed = 930818,
  modelSeed = 8888,

  # ----------------------------------------------------------
  # Implausible laboratory values
  #
  # 261110 removed outliers with an iterative mean +- 3 SD rule
  # learned on the training set, which deleted training rows and
  # winsorized everything else. 261207 uses the plausible range
  # declared in inst/settings/features.csv instead: a value outside
  # it is a recording error, so it is set to MISSING and goes
  # through the same bagged-tree imputation as any other missing
  # predictor. No row is deleted for an implausible lab, and the
  # bounds are a property of the assay rather than of this sample.
  #
  # 02 writes lab_implausible.csv with the count per variable per
  # arm, so the size of this is on the record.
  #
  # features.csv is the ONLY source of these ranges. The hard-coded
  # height and weight limits that used to sit in
  # inst/sql/CreateFeatures.sql are gone, so a range is changed in one
  # place and the RWD, the extraction and the report cannot disagree.
  #
  # BMI is derived rather than measured, so features.csv has no row
  # for it and it carries its own range here. 15-100 kg/m2 is
  # deliberately wider than a clinically plausible BMI: height and
  # weight are each screened against their own range first, so what
  # is left for this bound to catch is a unit or data-entry error that
  # survived both -- not an unusual patient. A real BMI of 52 is a
  # finding, and the spline should see it.
  # ----------------------------------------------------------
  extraPlausibleBounds = list(
    bmi = c(lower = 15, upper = 100)
  ),

  # ----------------------------------------------------------
  # Splines
  # ----------------------------------------------------------
  knotProbs = c(0.10, 0.50, 0.90),

  # ----------------------------------------------------------
  # Cross-validation
  # ----------------------------------------------------------
  kFolds = 5,

  # A T-learner fits one model per arm, so the smallest arm decides
  # whether it can run at all. The new-user cohorts are much smaller
  # than the prevalent-user ones, especially high + ezetimibe, so
  # expect this to fire there.
  minArmTrainSize = 100,

  # ----------------------------------------------------------
  # Gradient boosting  (s_boost, t_boost)
  #
  # A third engine beside ridge and lasso, and the only non-linear
  # one: a tree finds interactions and thresholds without being told
  # where to look, which is the thing the spline designs can only
  # approximate. Both meta-learners get one, so the comparison stays
  # S vs T across all three engines.
  #
  # There is no spline variant, deliberately. A basis expansion of a
  # predictor buys a tree nothing -- it already splits wherever it
  # likes -- so s_boost and t_boost are registered with
  # design = "linear" and the design axis simply does not apply.
  #
  # WHAT THIS COSTS. fitXgb() random-searches boostSearchRounds
  # hyperparameter combinations, each scored by a 5-fold xgb.cv of up
  # to 500 rounds with early stopping, then refits once at the chosen
  # depth. Per setting that is
  #
  #   s_boost   1 fit  x 2 predictor sets  =  2
  #   t_boost   4 arms x 2 predictor sets  =  8
  #                                          --
  #                                          10 fitXgb calls
  #   x boostSearchRounds                  = 200 xgb.cv runs
  #
  # and there are twelve settings. Turning this on multiplies Step 1
  # by roughly an order of magnitude; boostSearchRounds is the knob
  # if that is too much, and dropping it to 10 halves the cost at
  # some risk of a worse hyperparameter.
  #
  # xgboost uses every core by default. On a shared analysis server
  # that is worth knowing before starting a twelve-setting run.
  # ----------------------------------------------------------
  includeBoost = TRUE,
  boostSearchRounds = 20,

  # ----------------------------------------------------------
  # Step 1: choosing the model
  #
  # The criterion is the error of the FACTUAL prediction: the
  # predicted outcome under the arm the patient actually received,
  # against the observed value. Both S- and T-learners produce a
  # prediction for every arm, so this is defined and comparable for
  # every candidate.
  #
  #   rmseOwn / maeOwn / r2Own   factual prediction error
  #   rmseWorstArm               the worst per-arm RMSE, as a guard
  #                              against a model that is accurate on
  #                              the big arms and useless on a small
  #                              one
  #
  # rmseOwn is on the scale of the setting's outcome, so it compares
  # learners WITHIN a setting and never across outcomes -- not even
  # across the two ratio outcomes, whose row counts differ.
  # r2Own compares datasets only when their outcome variance is
  # similar, which RACING's is not -- see the README.
  # ----------------------------------------------------------
  selectionDataset = "internalTest",
  selectionMetric = "rmseOwn",

  # ----------------------------------------------------------
  # Overriding the Step 1 winner
  #
  # NULL  the winner is whichever model scores best on
  #       selectionMetric / selectionDataset. The default.
  #
  # Otherwise, name the model Step 2 should use instead:
  #
  #   step1Override = list(
  #     predictorSet = "demographicsAndLabs",
  #     learner      = "t_ridge_spline"
  #   )
  #
  # or, to differ by setting, a list keyed by setting name:
  #
  #   step1Override = list(
  #     ascvd_ldl     = list(predictorSet = "allFeatures",
  #                          learner      = "s_lasso_linear"),
  #     overall_ldl   = list(predictorSet = "allFeatures",
  #                          learner      = "t_boost")
  #   )
  #
  # A setting not named in the keyed form keeps the automatic winner.
  #
  # 07 still FITS and scores every learner either way -- the override
  # changes only which one is handed to Step 2, so the comparison
  # table is unaffected and the choice stays auditable. The override
  # is recorded in step1_best_model.csv and printed in the log, since
  # a reader must not mistake a hand-picked model for a won one.
  #
  # To re-run Step 2 with a different model WITHOUT refitting
  # anything, use code/run_step2.R instead; it rebuilds the selection
  # from hte_step1_results.rds.
  # ----------------------------------------------------------
  step1Override = NULL,

  # ----------------------------------------------------------
  # Step 2: predicted benefit
  #
  # Both definitions are produced, always, and neither is switchable:
  #
  #   optimal   optimal therapy is the arm with the LOWEST predicted
  #             outcome; a patient is concordant when that is the arm
  #             they received. 07c validates this over all four arms
  #             and 09 runs the concordance split on the clinical
  #             endpoint.
  #   pair      the fixed pairwise contrast benefitPair below, which
  #             07b hands to 08 and which defines tau in 09.
  #
  # Both outcomes are lower-is-better, so the rule is the same on
  # either scale.
  # ----------------------------------------------------------

  # Primary pairwise contrast: tau = E[Y | modEze] - E[Y | highMono].
  # Negative tau = the combination does better. This is the 261106
  # contrast and the only one RACING can validate.
  benefitPair = c(control = "highMono", treated = "modEze"),

  # Every pairwise contrast put through 08 as a secondary analysis.
  # NULL for all six, list() to switch the pairwise panel off.
  benefitPairsSecondary = NULL,

  # Trim on the only propensity left in the project: the balancing
  # score 07c matches concordant to discordant patients on. It pairs
  # patients and never weights an outcome -- there is no IPTW
  # anywhere in this study, and with the AIPW pseudo-outcome gone
  # there is no cross-fitted nuisance either.
  pHatTrim = c(0.05, 0.95),

  # RACING randomization mapped onto the arm codes.
  #   Group 0 = high-intensity statin monotherapy
  #   Group 1 = moderate-intensity statin + ezetimibe
  racingArmMap = c("0" = "highMono", "1" = "modEze"),
  racingArms = c("highMono", "modEze"),

  # ----------------------------------------------------------
  # RACING is used WHOLE, in every setting.
  #
  # Including the new-user settings. RACING randomized patients who
  # were largely already on lipid-lowering therapy, so restricting
  # it to a statin-naive subset would shrink the only external
  # validation this study has and would answer a question the trial
  # was not designed for. In the new-user settings RACING is
  # therefore a transportability check -- the development population
  # is LLT-naive and the trial population is not -- and every RACING
  # table says which setting it came from.
  #
  # This is the other reason priorStatin and priorEzetimibe are
  # dropped from the new-user predictor sets rather than left
  # constant: a single-level factor in train would force every
  # RACING patient with prior therapy to NA and silently delete
  # them. 03 asserts that the full trial survives.
  # ----------------------------------------------------------
  racingUseFullPopulation = TRUE,

  # ----------------------------------------------------------
  # Calibration for benefit of ONE drug pair  (08.calibration.R)
  #
  # The drug-pair arm of the reference paper's validation, and these
  # are its choices. Dennis et al group the RWD into DECILES of
  # predicted benefit and contrast the two classes inside each decile
  # with "adjusted linear regression models including all predictive
  # and prognostic features as covariates"; in the trial datasets they
  # use QUINTILES instead, "due to the lower number of participants
  # than in CPRD".
  #
  # RACING is not adjusted because it is randomized: within a quintile
  # the two arms are comparable by design, and adjusting would spend
  # degrees of freedom to remove confounding that is not there.
  #
  # The other arm of the paper's validation -- model-concordant vs
  # model-discordant, 1:1 matched, unadjusted paired difference -- is
  # 07c.optimalTherapy.R.
  # ----------------------------------------------------------
  # Five everywhere, RWD included.
  #
  # The reference paper uses deciles in CPRD and quintiles in the
  # trials, and 261207 copied that. Ten groups turned out to be the
  # wrong trade here: the plot became hard to read, and -- the real
  # problem -- a decile of this cohort can hold fewer rows than the
  # ~20 adjustment terms the full predictor set spends, which left
  # groups rank-deficient and unusable. calibrationForBenefit()
  # refuses those rather than reporting them, so deciles bought noise
  # and lost points.
  #
  # CPRD is an order of magnitude larger than this extract; the
  # paper's choice does not transfer on size alone. Raise this again
  # if the groups turn out to be comfortably large -- the `reason`
  # column in calibration_for_benefit.csv is what says so.
  calibrationGroupsRwd = 5,
  calibrationGroupsRct = 5,
  calibrationAdjustRwd = TRUE,
  calibrationAdjustRct = FALSE,
  calibrationAllModels = TRUE,
  calibrationAllModelsIndividualPlots = TRUE,

  # ----------------------------------------------------------
  # Survival  (09.survival.R; RACING only)
  #
  # Two comparisons, both on the randomized trial:
  #
  #   concordant vs discordant   did the patients whose randomized arm
  #                              matched their predicted optimal arm do
  #                              better on the clinical endpoint? The
  #                              reference paper's Figure 4 analogue.
  #
  #   within HPB and within LPB  split the trial at the pragmatic
  #                              benefit threshold, then compare
  #                              moderate + ezetimibe against
  #                              high-intensity statin INSIDE each
  #                              group, on the Kaplan-Meier absolute
  #                              risk difference and the KM curves.
  #                              Both comparisons stay randomized,
  #                              which the paper could not do in CPRD.
  #
  # The threshold itself is per outcome, in analysisConfig$outcomes --
  # see the note there. benefitCutPointQuantiles adds data-driven
  # cut-points as a sensitivity panel, and those are quantiles of tau
  # so they need no scale of their own.
  # ----------------------------------------------------------
  survivalTimeVar = "primaryEventDays",
  survivalEventVar = "primaryEvent",
  survivalMaxDays = 1095,

  # ----------------------------------------------------------
  # Where to split HPB from LPB
  #
  # "quantile"  the split is a QUANTILE of predicted benefit in the
  #             dataset being split -- RACING, since 09 is RACING
  #             only. benefitCutPointPrimaryQuantile is the primary
  #             split and benefitCutPointQuantiles the panel around
  #             it.
  # "fixed"     the split is the per-outcome number in
  #             analysisConfig$outcomes$<outcome>$benefitCutPoint.
  #
  # Quantile is the default because a clinically fixed threshold is
  # not knowable in advance here. How much extra LDL lowering the
  # model predicts for anyone depends on the fitted model and on the
  # population it was fitted in, and both move between the eight
  # settings. A fixed -5 mg/dL could leave 95% of RACING on one side
  # in one setting and 20% in another, and the first of those is not
  # a subgroup analysis -- it is the overall trial result printed
  # twice, with "concordant" reduced to a relabelling of the
  # randomized arm. 09 warns when that happens; a quantile split
  # cannot make it happen.
  #
  # The cost is that the threshold is not a clinical quantity and is
  # not comparable across settings, so every table and figure 09
  # writes carries the cut-point VALUE on the outcome's own scale
  # beside the quantile it came from. Read the value, not the
  # quantile, when asking whether a split was clinically meaningful.
  #
  # The median is the primary because it is the split that maximises
  # the events available to the within-group randomized comparison,
  # which is the only comparison here with a clean interpretation.
  # ----------------------------------------------------------
  benefitCutPointMode = "quantile",
  benefitCutPointPrimaryQuantile = 0.50,
  benefitCutPointQuantiles = c(0.25, 0.50, 0.75),

  # Used when benefitCutPointMode is "fixed", and as the fallback for
  # a script sourced with no setting active. The live per-outcome
  # values are in analysisConfig$outcomes.
  benefitCutPoint = 0,
  benefitCutPointsExtra = numeric(0),

  survivalPlotAllCutPoints = TRUE,
  survivalMinGroupSize = 50,

  survivalPlotYMax = 0.30,
  survivalPlotBreakDays = 365,
  survivalPlotBreakY = 0.05,
  survivalArmLabels = c(
    "High-intensity statin",
    "Moderate statin + ezetimibe"
  ),
  survivalGroupLabels = c(
    higher = "Higher predicted benefit (HPB)",
    lower = "Lower predicted benefit (LPB)"
  ),

  # LDL target attainment in 08. Only meaningful on the mg/dL
  # outcome; 08 skips it when the setting's outcome is lnRatio.
  ldlTargets = c(55, 70),

  # ----------------------------------------------------------
  # Subgroup survival analyses, by ACHIEVED 1-year LDL
  #
  # 09 repeats its RACING analysis restricted to participants whose
  # 1-year LDL was at or above each of these, in mg/dL. These are the
  # guideline targets, so the subgroups are "did not reach 70" and
  # "did not reach 55" -- the patients for whom the treatment
  # decision is still live.
  #
  # The thresholds are mg/dL whatever the setting's outcome is. The
  # lnRatio settings model a log ratio but the extract still carries
  # ldlAt1Year, and 55 / 70 mean nothing on a log scale.
  #
  # READ THESE AS EXPLORATORY. 1-year LDL is measured AFTER
  # randomisation, so conditioning on it is not a subgroup in the
  # usual sense -- it breaks the randomisation it is applied to.
  # Moderate + ezetimibe lowers LDL more, so "still above 70 despite
  # treatment" selects a differently-prognostic patient in that arm
  # than in the high-intensity arm: worse response, worse adherence,
  # or a higher starting point. The arm comparison inside such a
  # subgroup is therefore confounded by whatever made the LDL stay
  # high, and 09 says so beside every table it writes.
  #
  # Empty this vector to switch the block off.
  # ----------------------------------------------------------
  survivalLdlSubgroups = c(70, 55)
)

# ============================================================
# Arm helpers
#
# Everything downstream asks these rather than hard-coding an arm
# name or a cohort id, so adding or renaming an arm is a change to
# analysisConfig$arms alone.
# ============================================================

#' Arm codes, reference level first.
#'
#' model.matrix() treats the first level as the reference, so this
#' order is also the order of the dummy columns.
armLevels <- function(config = analysisConfig) {
  all <- names(config$arms)
  ref <- config$armReference

  if (!ref %in% all) {
    stop(
      "armReference '", ref, "' is not one of the arms: ",
      paste(all, collapse = ", ")
    )
  }

  c(ref, setdiff(all, ref))
}

#' Cohort id of each arm in one population, named by arm code.
armCohortIds <- function(population, config = analysisConfig) {
  popSpec <- config$populations[[population]]

  if (is.null(popSpec)) {
    stop(
      "Unknown population '", population, "'. Known: ",
      paste(names(config$populations), collapse = ", ")
    )
  }

  ids <- vapply(
    config$arms,
    function(a) {
      value <- a[[popSpec$cohortField]]
      if (is.null(value)) NA_integer_ else as.integer(value)
    },
    integer(1)
  )

  if (anyNA(ids)) {
    stop(
      "Arms with no '", popSpec$cohortField, "' cohort id for population '",
      population, "': ",
      paste(names(ids)[is.na(ids)], collapse = ", ")
    )
  }

  ids
}

#' Human-readable arm labels, named by arm code.
armLabels <- function(short = FALSE, config = analysisConfig) {
  vapply(
    config$arms,
    function(a) if (short) a$short else a$label,
    character(1)
  )
}

#' Every unordered pair of arms, as a list of c(control, treated).
armPairs <- function(config = analysisConfig) {
  codes <- names(config$arms)
  out <- list()

  for (i in seq_along(codes)) {
    for (j in seq_along(codes)) {
      if (j <= i) next
      out[[length(out) + 1]] <- c(control = codes[i], treated = codes[j])
    }
  }

  out
}

#' Unordered key for a contrast, so {a, b} and {b, a} are one pair.
#'
#' armPairs() enumerates each pair in registry order, which is not
#' necessarily the direction benefitPair is written in. Comparing the
#' ordered pair would let the primary contrast through the secondary
#' filter a second time, under the opposite sign.
pairKey <- function(pair) {
  paste(sort(c(pair[["control"]], pair[["treated"]])), collapse = "|")
}

#' The pairwise contrasts 08 runs as a secondary analysis.
secondaryArmPairs <- function(config = analysisConfig) {
  if (is.null(config$benefitPairsSecondary)) {
    pairs <- armPairs(config)
  } else if (length(config$benefitPairsSecondary) == 0) {
    return(list())
  } else {
    pairs <- config$benefitPairsSecondary
  }

  primaryKey <- pairKey(config$benefitPair)

  Filter(function(p) !identical(pairKey(p), primaryKey), pairs)
}

#' Short name for a contrast, used in file names and table columns.
pairTag <- function(pair) {
  paste0(pair[["treated"]], "_vs_", pair[["control"]])
}

# ============================================================
# Setting helpers
# ============================================================

#' The outcome spec of one setting.
settingOutcome <- function(settingName, config = analysisConfig) {
  spec <- config$settings[[settingName]]
  if (is.null(spec)) {
    stop(
      "Unknown setting '", settingName, "'. Known: ",
      paste(names(config$settings), collapse = ", ")
    )
  }

  outcome <- config$outcomes[[spec$outcome]]
  if (is.null(outcome)) {
    stop(
      "Setting '", settingName, "' names outcome '", spec$outcome,
      "', which is not in analysisConfig$outcomes."
    )
  }

  outcome
}

#' The outcome spec of whichever setting is currently selected.
#'
#' 08, 09 and 07c are written against config$outcomeVar and should
#' not have to know the outcome registry exists; this is how they get
#' a label and a unit for an axis without hard-coding "mg/dL" on a
#' plot of a log ratio. Falls back to matching config$outcomeVar when
#' no setting is active, and to a bare label when even that fails, so
#' a script sourced on its own still draws something sensible.
currentOutcomeSpec <- function(config = analysisConfig,
                               settingName = NULL) {

  if (is.null(settingName) &&
      exists("currentSetting", envir = globalenv())) {
    settingName <- get("currentSetting", envir = globalenv())
  }

  if (!is.null(settingName) && !is.null(config$settings[[settingName]])) {
    return(settingOutcome(settingName, config))
  }

  for (o in config$outcomes) {
    if (identical(o$var, config$outcomeVar)) return(o)
  }

  list(
    label = config$outcomeVar,
    var = config$outcomeVar,
    unit = "",
    shortLabel = config$outcomeVar,
    isLogRatio = FALSE
  )
}

#' Axis text for the treatment effect on the current outcome scale.
outcomeEffectLabel <- function(prefix = "Predicted",
                               config = analysisConfig) {
  spec <- currentOutcomeSpec(config)
  unit <- if (nzchar(spec$unit)) paste0(" (", spec$unit, ")") else ""
  paste0(prefix, " ", spec$shortLabel, " treatment effect", unit)
}

#' Every active setting built from one population.
settingsForPopulation <- function(population, config = analysisConfig) {
  active <- intersect(config$activeSettings, names(config$settings))
  Filter(
    function(s) identical(config$settings[[s]]$population, population),
    active
  )
}

#' Is this population a new-user (LLT-washout) population?
isNewUserPopulation <- function(population, config = analysisConfig) {
  isTRUE(config$populations[[population]]$newUser)
}

#' The benefit cut-point on the CURRENT setting's outcome scale.
#'
#' 09.survival.R splits RACING into higher- and lower-predicted-benefit
#' groups on this number, and 08 draws it on the tau distribution. It
#' has to follow the outcome, because tau is in mg/dL under `ldl` and
#' in log-ratio units under `lnRatio`.
#'
#' Falls back to the top-level analysisConfig$benefitCutPoint when the
#' outcome spec does not declare one, so a setting-less script still
#' gets a number.
currentBenefitCutPoint <- function(config = analysisConfig,
                                   settingName = NULL) {
  spec <- currentOutcomeSpec(config, settingName)
  cut <- spec$benefitCutPoint
  if (is.null(cut)) cut <- config$benefitCutPoint
  if (is.null(cut)) cut <- 0
  as.numeric(cut)
}

#' The primary HPB / LPB split for one predicted-benefit distribution.
#'
#' Resolved against the data rather than read from the configuration,
#' because the default mode is a quantile of tau. 09.survival.R calls
#' this once per population, after RACING's tau is attached.
#'
#' @param tau  predicted benefit of the dataset being split.
#' @return list(value, source, quantile, label) -- `value` on the
#'   outcome's own scale, and `label` ready to print.
resolveBenefitCutPoint <- function(tau, config = analysisConfig,
                                   settingName = NULL) {

  spec <- currentOutcomeSpec(config, settingName)
  unit <- if (nzchar(spec$unit)) paste0(" ", spec$unit) else ""

  fixed <- list(
    value = currentBenefitCutPoint(config, settingName),
    source = "fixed",
    quantile = NA_real_
  )
  fixed$label <- paste0(
    "fixed cut-point ", format(round(fixed$value, 4)), unit
  )

  if (!identical(config$benefitCutPointMode %||% "fixed", "quantile")) {
    return(fixed)
  }

  tau <- as.numeric(tau)
  tau <- tau[is.finite(tau)]

  # Nothing to take a quantile of, or a tau that does not vary: fall
  # back rather than split everyone into one group on a degenerate
  # quantile and say nothing about it.
  if (length(tau) < 2 || length(unique(tau)) < 2) {
    message(
      "resolveBenefitCutPoint: predicted benefit does not vary, so a ",
      "quantile split is not defined; using the ", fixed$label, "."
    )
    return(fixed)
  }

  p <- config$benefitCutPointPrimaryQuantile %||% 0.50
  value <- unname(stats::quantile(tau, probs = p, na.rm = TRUE))

  list(
    value = value,
    source = "quantile",
    quantile = p,
    label = sprintf(
      "%g%% quantile of predicted benefit = %s%s",
      100 * p, format(round(value, 4)), unit
    )
  )
}

#' Extra fixed cut-points for 09's sensitivity panel, same scale rule.
currentBenefitCutPointsExtra <- function(config = analysisConfig,
                                         settingName = NULL) {
  spec <- currentOutcomeSpec(config, settingName)
  extra <- spec$benefitCutPointsExtra
  if (is.null(extra)) extra <- config$benefitCutPointsExtra
  if (is.null(extra)) extra <- numeric(0)
  as.numeric(extra)
}

#' The model Step 2 should use in one setting, or NULL for the winner.
#'
#' Accepts either shape of analysisConfig$step1Override: one
#' list(predictorSet, learner) for every setting, or a list of those
#' keyed by setting name. Told apart by whether the entry has a
#' `learner` field -- a keyed list does not.
resolveStep1Override <- function(settingName = NULL,
                                 config = analysisConfig) {

  spec <- config$step1Override
  if (is.null(spec)) return(NULL)

  # Keyed by setting: pick this setting's entry, if it has one.
  if (is.null(spec$learner) && is.null(spec$predictorSet)) {
    if (is.null(settingName)) return(NULL)
    spec <- spec[[settingName]]
    if (is.null(spec)) return(NULL)
  }

  if (is.null(spec$predictorSet) || is.null(spec$learner)) {
    stop(
      "analysisConfig$step1Override must name both predictorSet and ",
      "learner. Got: ", paste(names(spec), collapse = ", ")
    )
  }

  list(
    predictorSet = as.character(spec$predictorSet),
    learner = as.character(spec$learner)
  )
}

#' How many groups of predicted benefit 08 cuts one dataset into.
#'
#' Deciles in the RWD, quintiles in RACING, following the reference
#' paper. The number is a property of the dataset's size, not of the
#' setting, so it lives here rather than being passed down.
calibrationGroupsFor <- function(datasetName, config = analysisConfig) {
  if (identical(datasetName, "racing")) {
    config$calibrationGroupsRct %||% 5
  } else {
    config$calibrationGroupsRwd %||% 10
  }
}

# ============================================================
# Harmonized variable registry
#
# The variables that exist under the same name AND the same coding
# in BOTH the OMOP extract and RACING.
#
# priorStatin is now binary -- any statin in day -365 to -1 -- which
# is the part of it that means the same thing in both sources.
# RACING's Base_Statin records the therapy a participant was on at
# randomization; the RWD intensity ordinal it used to be compared
# against was the intensity of the single most recent prescription
# within a year, which is a different quantity.
# ============================================================
labVariables <- c("ldl", "hdl", "tg", "ast", "alt", "hba1c")

harmonizedVariables <- list(
  numeric = c("age", "bmi", labVariables),
  category = c(
    "sex",
    "priorMi", "priorPci", "priorCabg",
    "priorStroke", "priorCkd", "pad",
    "htn", "dm",
    "priorStatin", "priorEzetimibe"
  )
)

# ============================================================
# Predictor sets
# ============================================================
predictorSets <- list(

  allFeatures = list(
    label = "All harmonized features",
    numeric = harmonizedVariables$numeric,
    category = harmonizedVariables$category
  ),

  demographicsAndLabs = list(
    label = "Age, sex and laboratory tests only",
    numeric = c("age", labVariables),
    category = "sex"
  ),

  # The nine routine features of Dennis et al, mapped onto what this
  # extract has: no diabetes duration and no eGFR, with CKD history
  # standing in for renal function.
  routineNine = list(
    label = "Routine clinical features (reference-paper analogue)",
    numeric = c("age", "bmi", "ldl", "hdl", "tg", "alt"),
    category = c("sex", "dm", "priorCkd")
  ),

  minimal = list(
    label = "Minimal (age, sex, LDL, prior LLT)",
    numeric = c("age", "ldl"),
    category = c("sex", "priorStatin", "priorEzetimibe")
  ),

  lipid = list(
    label = "Lipid profile only",
    numeric = c("age", "ldl", "hdl", "tg"),
    category = c("sex", "priorStatin", "priorEzetimibe")
  ),

  clinical = list(
    label = "Clinical history, no lipids or labs",
    numeric = c("age", "bmi"),
    category = c(
      "sex", "priorMi", "priorPci", "priorCabg", "priorStroke",
      "priorCkd", "pad", "htn", "dm",
      "priorStatin", "priorEzetimibe"
    )
  )
)

activePredictorSets <- c("allFeatures", "demographicsAndLabs")

#' The predictor sets one setting actually fits, with its exclusions
#' applied.
#'
#' A new-user setting drops priorStatin and priorEzetimibe, which are
#' constant there. A set left with no predictors at all is dropped
#' rather than handed to buildDesignSpec() to fail on.
#'
#' @param settingName  NULL for the raw active sets with no
#'   exclusions, which is what a script running outside a setting
#'   sees.
resolvePredictorSets <- function(settingName = NULL,
                                 config = analysisConfig) {

  sets <- predictorSets[intersect(activePredictorSets, names(predictorSets))]

  if (length(sets) == 0) {
    stop(
      "activePredictorSets does not match any entry of predictorSets: ",
      paste(activePredictorSets, collapse = ", ")
    )
  }

  drop <- character(0)
  if (!is.null(settingName)) {
    drop <- config$settings[[settingName]]$excludePredictors
    if (is.null(drop)) drop <- character(0)
  }

  if (length(drop) == 0) return(sets)

  out <- list()
  for (nm in names(sets)) {
    s <- sets[[nm]]
    s$numeric <- setdiff(s$numeric, drop)
    s$category <- setdiff(s$category, drop)

    if (length(s$numeric) + length(s$category) == 0) {
      message(
        "Predictor set '", nm, "' is empty once ",
        paste(drop, collapse = ", "), " are excluded; it is skipped."
      )
      next
    }

    out[[nm]] <- s
  }

  if (length(out) == 0) {
    stop(
      "Every active predictor set is empty once ",
      paste(drop, collapse = ", "), " are excluded."
    )
  }

  out
}

#' Every variable the active predictor sets of one setting ask for.
#'
#' 02 and 03 use this to decide which columns must exist, which get
#' imputed, and which a row must have in order to stay in the
#' analysis population. Taking the union over all of predictorSets
#' instead would let an inactive set change the analysis population.
activePredictorVariables <- function(settingName = NULL,
                                     config = analysisConfig) {
  sets <- resolvePredictorSets(settingName, config)

  list(
    numeric = unique(unlist(lapply(sets, function(s) s$numeric))),
    category = unique(unlist(lapply(sets, function(s) s$category)))
  )
}

#' The union over every active setting built from one population.
#'
#' 02 runs once per population and writes one dataset per setting, so
#' it has to keep every column any of those settings will ask for.
populationPredictorVariables <- function(population,
                                         config = analysisConfig) {
  settingNames <- settingsForPopulation(population, config)

  if (length(settingNames) == 0) {
    return(activePredictorVariables(NULL, config))
  }

  parts <- lapply(settingNames, activePredictorVariables, config = config)

  list(
    numeric = unique(unlist(lapply(parts, function(p) p$numeric))),
    category = unique(unlist(lapply(parts, function(p) p$category)))
  )
}

local({
  used <- unique(unlist(lapply(
    predictorSets[intersect(activePredictorSets, names(predictorSets))],
    function(s) c(s$numeric, s$category)
  )))
  unused <- setdiff(
    c(harmonizedVariables$numeric, harmonizedVariables$category),
    used
  )
  if (length(unused) > 0) {
    message(
      "Harmonized variables not used by any active predictor set: ",
      paste(unused, collapse = ", ")
    )
  }
})

# ============================================================
# Learner registry
#
#   family : slearner | tlearner          (the two the design asks for)
#   design : "linear" | "spline"
#   engine : "ridge" | "lasso" | "boost"
#
# The X-, R- and DR-learners of 261106 are gone. All three estimate a
# binary propensity and orthogonalize a binary contrast against it;
# neither operation is defined over four arms, and Step 1 is a
# prediction problem that needs no propensity at all.
# ============================================================
learnerRegistry <- list(

  s_ridge_linear = list(family = "slearner", engine = "ridge", design = "linear"),
  s_ridge_spline = list(family = "slearner", engine = "ridge", design = "spline"),
  s_lasso_linear = list(family = "slearner", engine = "lasso", design = "linear"),
  s_lasso_spline = list(family = "slearner", engine = "lasso", design = "spline"),

  t_ridge_linear = list(family = "tlearner", engine = "ridge", design = "linear"),
  t_ridge_spline = list(family = "tlearner", engine = "ridge", design = "spline"),
  t_lasso_linear = list(family = "tlearner", engine = "lasso", design = "linear"),
  t_lasso_spline = list(family = "tlearner", engine = "lasso", design = "spline"),

  s_boost = list(family = "slearner", engine = "boost", design = "linear"),
  t_boost = list(family = "tlearner", engine = "boost", design = "linear")
)

activeLearners <- c(
  "s_ridge_linear", "s_ridge_spline", "s_lasso_linear", "s_lasso_spline",
  "t_ridge_linear", "t_ridge_spline", "t_lasso_linear", "t_lasso_spline"
)

if (isTRUE(analysisConfig$includeBoost)) {
  activeLearners <- c(activeLearners, "s_boost", "t_boost")
}
