# 261207 — four-arm LDL response prediction, then HTE

A revision of 261110 along the lines of Dennis et al, *Lancet* 2025
(the five-drug-class model for type 2 diabetes).

**Step 1** builds a model that predicts the 1-year LDL response
**under each of four treatment arms**, and picks the one that predicts
best. **Step 2** feeds that model into the HTE framework of 261106,
which is used **without a single edit**.

261110 is untouched. Everything here is new or a copy.

---

## 0. Why 261110 was revised

261110 ran, and its headline number looked reasonable: factual RMSE on
RACING was 22.7–24.6 mg/dL, no worse than internal validation. But the
arm effects it learned were pharmacologically impossible.

| arm | 261110 predicted 1-year LDL | expected from equal baselines |
|---|---|---|
| `highMono` | **66** (lowest) | 60 |
| `modEze` | 75 | 62 |
| `modMono` | 78 | 78 |
| `highEze` | **80 (highest)** | **48 (lowest)** |

The model said **adding ezetimibe to a high-intensity statin raises
1-year LDL by 14 mg/dL**. RACING randomized `modEze` against
`highMono` and found the combination ~8 mg/dL *lower*; the model
predicted ~9 mg/dL *higher*. Sign reversed.

The statin-intensity axis was fine (modMono − highMono = +12, expected
+18). Only the **ezetimibe axis** was broken, and `baseline_rwd_train.csv`
said why:

```
priorStatinGroup   highMono  modMono  modEze  highEze     SMD = 1.084
  0 none             63.3%    90.9%   46.5%   32.5%
  1 low/moderate     36.7%     2.9%   47.5%   22.0%
  2 high              0.0% <   6.3%    6.0%   45.5%
```

The cohort definitions were **not symmetric**. Each monotherapy arm was
a new user of *its own* statin intensity, so `highMono` structurally
could not contain a prior high-intensity statin user — exactly zero of
2,401. The ezetimibe arms washed out only ezetimibe, so 45.5% of
`highEze` were continuing a high-intensity statin.

So `highEze vs highMono` was never a treatment contrast. It compared
**patients who had failed high-intensity monotherapy** against
**patients just starting it**. And because `highMono` is the reference
level of the treatment factor, the `priorStatinGroup = 2` main effect
was estimated from zero patients, leaving the counterfactual `highMono`
prediction unidentified for the 1,088 patients who had one.

Three things follow, and they are what this folder changes.

---

## 1. Four cohort sets

Each arm now has four cohorts: plain and ASCVD, each in a
**prevalent-user** and a **new-user** flavour.

| code | arm | ASCVD | plain | ASCVD new-user | plain new-user |
|---|---|---|---|---|---|
| `modMono` | Moderate statin monotherapy | 1925 | 1924 | 1926 | 1927 |
| `modEze` | Moderate statin + ezetimibe | 1855 | 1856 | 1920 | 1921 |
| `highMono` | High statin monotherapy **(reference)** | 1916 | 1917 | 1918 | 1919 |
| `highEze` | High statin + ezetimibe | 1913 | 1912 | 1922 | 1923 |

The **new-user** cohorts require no lipid-lowering therapy in the 365
days before index, **identically in every arm**. That is the fix: all
four arms become the same kind of treatment decision, baseline LDL
means "untreated LDL" everywhere, and no interaction cell is
structurally empty.

The **prevalent-user** cohorts are kept as a wider-population
sensitivity analysis. They still carry the confounding described
above — read `arm_balance_pairwise.csv` before reporting anything from
them.

Expect the new-user cohorts to be much smaller. Projecting 261110's
training counts through the washout:

| arm | prevalent | new-user (projected) |
|---|---|---|
| `modMono` | 13,340 | 12,123 |
| `highMono` | 2,401 | 1,520 |
| `modEze` | 1,599 | 744 |
| `highEze` | 345 | **112** |

`minArmTrainSize = 100`, so `highEze` sits right on the cliff. If the
T-learner refuses, the S-learner still runs; if `highEze` is unusable,
consider a three-arm analysis — the primary contrast
(`modEze` 744 vs `highMono` 1,520) survives comfortably.

### Checks worth making on the new cohort definitions

- **Prior observation ≥ 365 days.** The 261110 definitions required
  `0` days. Without it, "no statin in the prior year" is also satisfied
  by "no data in the prior year", and referral patients who were
  treated elsewhere pass the washout.
- **Washout on exposure overlap, not just exposure start.** A criterion
  on `event starts` in the window misses a long prescription that began
  before it and is still running at index.
- **Ezetimibe washed out over the full 365 days**, not only on the
  index date, or a patient on ezetimibe monotherapy can enter a
  "monotherapy" arm.

`02.rwd_preprocessing.R` warns if a population declared new-user turns
out to contain prior statin or ezetimibe.

---

## 2. `priorStatin` and `priorEzetimibe` are binary

Both are now **1 if there was any exposure in day −365 to −1, else 0**
(`inst/sql/CreateFeatures.sql`, blocks 13 and 14).

The 261110 intensity ordinal is gone for two reasons.

**It was partly a function of the arm** — the empty cell above. Binary
has no empty cell: `highMono` 36.7%, `modMono` 9.1%, `modEze` 53.5%,
`highEze` 67.5%, smallest cell 112.

**Intensity did not harmonize with RACING.** `Base_Statin` is the
therapy a participant was *on at randomization*; the RWD ordinal was
the intensity of the *single most recent prescription within a year*,
which includes people who stopped months earlier. "Was receiving statin
therapy" means the same thing in both sources; "was receiving a
high-intensity statin" does not. RACING keeps the ordinal as
`baseStatinIntensity` for descriptive tables only — it never enters a
model.

`priorEzetimibe` also gets a real window. 261110 asked whether
ezetimibe was dispensed on *exactly* the date of the selected prior
statin prescription, so a patient with no prior statin had no window at
all and scored 0 whatever their history.

In the **new-user settings both are constant**, so they are removed
from the predictors via `settings$excludePredictors`. That is not
cosmetic: a single-level factor in train would force every RACING
participant with prior therapy to `NA` when 03 aligns factor levels,
and 07 would delete them without anything saying so.

---

## 3. Two outcomes, two models

| key | `outcomeVar` | what it is |
|---|---|---|
| `ldl` | `ldlAt1Year` | the 1-year LDL, mg/dL |
| `lnRatio` | `lnLdlRatio` | `log(1-year LDL / baseline LDL)` |

Statin and ezetimibe efficacy is **multiplicative** — a percentage
reduction — so `lnRatio` is the scale the pharmacology lives on, and it
removes the part of a between-arm difference that is only a difference
in starting LDL.

`lnLdlRatio` is built in 02 from the **observed** baseline LDL, before
imputation. A patient with no baseline LDL has no `lnRatio` and drops
out of those settings rather than carrying an outcome whose denominator
was invented. `outcome_availability.csv` reports how many that is, per
arm.

Both outcomes are lower-is-better, so every sign convention downstream
is unchanged: optimal arm = lowest prediction, negative tau = the
treated arm wins.

> `rmseOwn` is on the scale of its setting's outcome. It compares
> learners **within** a setting and is meaningless **across** the two.

---

## 4. The eight settings

Setting = population × outcome. Each is an independent end-to-end
analysis with its own folder; nothing is pooled.

| setting | population | outcome | prior-LLT predictors |
|---|---|---|---|
| `ascvd_ldl` / `ascvd_lnRatio` | ASCVD, prevalent | mg/dL / log ratio | kept |
| `overall_ldl` / `overall_lnRatio` | overall, prevalent | mg/dL / log ratio | kept |
| `ascvdNew_ldl` / `ascvdNew_lnRatio` | ASCVD, new user | mg/dL / log ratio | **dropped** |
| `overallNew_ldl` / `overallNew_lnRatio` | overall, new user | mg/dL / log ratio | **dropped** |

The populations overlap heavily — new-user ⊂ prevalent-user, ASCVD ⊂
plain — so the train/validation split is drawn **once over the union of
all sixteen arm cohorts**. A patient is on the same side of it in every
setting.

`run_analysis.R` sets `analysisConfig$outcomeVar` per setting before
sourcing anything, so 07/07b/07c/08/09 read `config$outcomeVar` and
never need to know the outcome registry exists.

---

## 5. Laboratory values: plausible range, not an SD rule

261110 trimmed outliers with an iterative mean ± 3 SD rule learned on
the training set. That **deleted training rows** (losing the outcome and
every other covariate with them) and **winsorized everything else** to
bounds that moved whenever the cohort moved.

261207 uses the plausible range declared per lab in `features.csv` —
the same range the extraction already applies in
`R/selectBaselineLabs.R`. A value outside it is a recording error, so
it becomes **missing** and is imputed with everything else. No row is
deleted for it. `lab_implausible.csv` reports the count per variable.

**RACING is deliberately exempt.** No plausible-range filter and no
winsorizing: the trial values are protocol-collected and already clean,
and clipping an external validation set into the development set's
range hides the one thing an external validation is for. If RACING sits
outside the range the model was fitted on, that *is* the finding.

---

## 6. How much gets imputed

`lab_missingness.csv` answers this directly, per variable **per arm**,
measured **before** imputation and after implausible values have been
turned into `NA` — which is the honest number, because that is what the
bagged-tree imputer sees.

What is imputed and what is not:

| | RWD | RACING |
|---|---|---|
| numeric predictors (`ldl`, `hdl`, `tg`, `ast`, `alt`, `hba1c`, `bmi`, `age`) | **imputed** (bagged trees, fitted on train only) | **not imputed** — complete case per predictor set in 07 |
| categorical predictors | complete case (episode dropped) | complete case |
| outcomes | **never** | never |

Two consequences worth keeping in mind:

- The imputer does **not** see `W`. That avoids baking the arm into a
  predictor, but it also means imputed values are arm-neutral, so real
  between-arm differences in an imputed variable are **attenuated**.
- `baseline_rwd_train.csv` is produced **after** imputation, so it does
  not reveal missingness. Read `lab_missingness.csv` beside it.

`racing_missingness.csv` does the same for the trial, where the number
means something different: not "how much is invented" but **how many
participants a predictor set will drop**.

---

## 7. RACING is used whole, in every setting

Including the new-user settings. RACING randomized a largely
statin-experienced population, so restricting it to a naive subset
would discard most of the only external validation this study has.

In the new-user settings RACING is therefore a **transportability
check** — the development population is LLT-naive, the trial population
is not — and every RACING table says which setting it came from.
`03.rct_preprocessing.R` asserts that no participant is lost to
factor-level alignment, which is the silent failure mode this guards.

---

## 8. Pipeline

```
runStudy.R                       CDM extraction, all 16 arm cohorts

code/run_analysis.R
  ├─ per population (4)
  │    02.rwd_preprocessing.R
  └─ per setting (8)
       03.rct_preprocessing.R    RACING, aligned to this setting
       07.model_comparison.R     ◀ STEP 1
       07b.contrast.R            ◀ bridge
       08.calibration.R          ◀ STEP 2a (261106, unmodified)
       09.survival.R             ◀ STEP 2b (261106, unmodified)
       07c.optimalTherapy.R      ◀ STEP 2c
```

### Step 1 — `07.model_comparison.R`

Candidates are **S-learners** (one model, arm as a feature, every
predictor interacted with arm — the Dennis et al construction) and
**T-learners** (one model per arm), over ridge / lasso and linear /
spline. 8 combinations × 2 predictor sets.

Scoring is the **factual prediction**: the predicted outcome under the
arm the patient actually received. `selectionMetric = "rmseOwn"` on
internal validation, with `rmseWorstArm` reported alongside.

> In 261110 the internal-validation ranking was **anti-correlated**
> with the RACING ranking (Spearman −0.29). Nothing in the selection
> criterion rewards transportability, and `internalTest` shares every
> RWD-specific artefact with `train`. Read
> `step1_model_comparison.csv` across datasets, not just the winner.

### The bridge — `07b.contrast.R`

Turns the four counterfactual predictions into the binary `W` and
scalar `τ` that 08 and 09 take, cross-fitting the nuisances inside each
dataset. Primary contrast `modEze vs highMono`; the other five run as
secondary, RWD only.

### Step 2 — unchanged

`08.calibration.R` and `09.survival.R` are byte-for-byte 261106, apart
from axis labels that now follow the setting's outcome unit and the LDL
target-attainment block, which is skipped on the log-ratio scale
(the targets are 55 and 70 **mg/dL**).

---

## 9. Running it

```r
source("runStudy.R")             # once, against the CDM; needs all 16 cohorts
source("code/run_analysis.R")    # the analysis
```

Offline checks, base R only — no dplyr, glmnet, xgboost or database:

```r
Rscript code/tests/test_fourarm.R
```

Covers the arm registry and the 16 cohort ids, the four-level design
matrix, the counterfactual matrices, recovery of known arm effects, the
optimal-therapy rule, the 1:1 matcher, the Step 1 → Step 2 bridge
ordering, the setting/outcome resolution and the prior-LLT exclusions,
and the plausible-range handling.

---

## 10. Output

Per setting, under `output/<setting>/`:

| file | contents |
|---|---|
| `table/lab_missingness.csv` | missing per variable per arm, **before imputation** |
| `table/lab_implausible.csv` | values outside the plausible range, set to missing |
| `table/outcome_availability.csv` | both outcomes, per arm |
| `table/racing_missingness.csv` | what RACING loses, per predictor |
| `table/arm_balance_pairwise.csv` | SMD for all six arm pairs |
| `table/step1_model_comparison.csv` | every learner × predictor set × dataset |
| `table/step1_best_model.csv` | the Step 1 winner |
| `table/contrast_summary.csv` | τ per contrast per dataset |
| `table/calibration_*.csv` | from `08`, per contrast |
| `table/survival_*.csv` | from `09`, primary contrast |
| `table/optimal_therapy_*.csv` | from `07c` |
| `plot/step1_predicted_vs_observed_<ds>.pdf` | factual prediction check |
| `plot/calibration_*`, `plot/surv_*` | from `08` / `09` |

Cross-setting, under `output/`: `summary_step1_best_models.csv`,
`summary_lab_missingness.csv`, `summary_outcome_availability.csv`,
`summary_arm_balance.csv`, `summary_optimal_therapy.csv`,
`summary_survival_main.csv`, `summary_contrasts.csv` — side by side
only, nothing pooled.

---

## 11. Known risks

- **`highEze` may not survive the washout.** ~112 training rows
  projected, against `minArmTrainSize = 100`. Check
  `rwd_population_counts.csv` first; a three-arm analysis may be the
  honest answer.
- **The prevalent-user settings are still confounded by indication.**
  The binary `priorStatin` removes the structural empty cell, which
  makes the contrast *estimable*; it does not make it *unbiased*. The
  ezetimibe arms there are still escalation patients.
- **Nested populations.** new-user ⊂ prevalent-user and ASCVD ⊂ plain,
  so a difference between two settings is not a contrast between two
  patient groups.
- **`r2Own` on RACING is not comparable to `r2Own` on internal
  validation.** The trial's outcome variance is ~67% of the RWD's, so
  the same RMSE gives a much worse R². In 261110, RACING RMSE was
  *better* than internal while R² was negative. Read `rmseOwn`, and read
  calibration slope and intercept for whether the model transports.
- **Nothing is matched or weighted**, so every arm contrast rests on the
  covariates in the outcome model being sufficient.
