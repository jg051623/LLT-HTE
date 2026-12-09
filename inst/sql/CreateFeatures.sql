-- ============================================================
-- CreateFeatures.sql
--
-- The per-cohort covariate blocks. Run once per target cohort by
-- R/createFeatures.R.
--
-- REQUIRES #feature_concept_sets, built once per session by
-- CreateConceptSets.sql before the cohort loop. It used to be built
-- at the top of this file, which meant resolving it again for every
-- cohort even though it does not depend on one.
--
-- #feature_concept_sets is the RESOLVED set -- descendants expanded,
-- excluded concepts already subtracted -- so it has no is_excluded
-- column and must not be filtered on one.
--
-- Plausible ranges are NOT applied here. features.csv is the single
-- source and code/02.rwd_preprocessing.R applies it, so a value
-- outside the range becomes MISSING and is counted per variable per
-- arm instead of vanishing silently at extraction.
-- ============================================================

IF OBJECT_ID('tempdb..#cov_1', 'U') IS NOT NULL
	DROP TABLE #cov_1;

IF OBJECT_ID('tempdb..#cov_2', 'U') IS NOT NULL
	DROP TABLE #cov_2;

IF OBJECT_ID('tempdb..#cov_3', 'U') IS NOT NULL
	DROP TABLE #cov_3;

IF OBJECT_ID('tempdb..#cov_4', 'U') IS NOT NULL
	DROP TABLE #cov_4;

IF OBJECT_ID('tempdb..#cov_5', 'U') IS NOT NULL
	DROP TABLE #cov_5;

IF OBJECT_ID('tempdb..#cov_6', 'U') IS NOT NULL
	DROP TABLE #cov_6;

IF OBJECT_ID('tempdb..#cov_7', 'U') IS NOT NULL
	DROP TABLE #cov_7;

IF OBJECT_ID('tempdb..#cov_8', 'U') IS NOT NULL
	DROP TABLE #cov_8;

IF OBJECT_ID('tempdb..#cov_9', 'U') IS NOT NULL
	DROP TABLE #cov_9;

IF OBJECT_ID('tempdb..#cov_10', 'U') IS NOT NULL
	DROP TABLE #cov_10;

IF OBJECT_ID('tempdb..#cov_11', 'U') IS NOT NULL
	DROP TABLE #cov_11;

IF OBJECT_ID('tempdb..#cov_12', 'U') IS NOT NULL
	DROP TABLE #cov_12;

IF OBJECT_ID('tempdb..#cov_13', 'U') IS NOT NULL
	DROP TABLE #cov_13;

IF OBJECT_ID('tempdb..#cov_15', 'U') IS NOT NULL
	DROP TABLE #cov_15;

IF OBJECT_ID('tempdb..#cov_14', 'U') IS NOT NULL
	DROP TABLE #cov_14;

-- 1. female
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    1 AS covariate_id,
    1 AS covariate_value
INTO #cov_1
FROM @target_database_schema.@target_cohort_table AS c
INNER JOIN @cdm_database_schema.person AS p
    ON c.subject_id = p.person_id
WHERE c.cohort_definition_id = @target_cohort_id
  AND p.gender_concept_id IN (SELECT concept_id FROM #feature_concept_sets WHERE covariate_id = 1);

--2.  Age
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date,
    2 AS covariate_id,
    YEAR(c.cohort_start_date) - p.year_of_birth AS covariate_value
INTO #cov_2
FROM @target_database_schema.@target_cohort_table AS c
INNER JOIN @cdm_database_schema.person AS p
    ON c.subject_id = p.person_id
WHERE c.cohort_definition_id = @target_cohort_id;


--3.  height 
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id, 
    c.cohort_start_date,
    3 AS covariate_id,
    ht.value_as_number AS covariate_value
INTO #cov_3
FROM @target_database_schema.@target_cohort_table AS c
OUTER APPLY (
    SELECT TOP (1)
        m.value_as_number,
        m.measurement_date,
        m.measurement_id
    FROM @cdm_database_schema.measurement AS m
    WHERE m.person_id = c.subject_id
      AND m.measurement_concept_id IN (3036277)         -- height
      AND m.value_as_number IS NOT NULL
      -- Plausible range: NOT here. inst/settings/features.csv is the
      -- single source (height plausible_lower / plausible_upper), and
      -- code/02.rwd_preprocessing.R applies it, so a value outside the
      -- range becomes MISSING and is counted per variable per arm in
      -- lab_implausible.csv instead of vanishing silently at
      -- extraction. A limit written here could not be reported and
      -- would quietly override features.csv.
      AND m.measurement_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
      AND m.measurement_date <= DATEADD(DAY,    7, CAST(c.cohort_start_date AS date))
    ORDER BY
        ABS(DATEDIFF(DAY, m.measurement_date, CAST(c.cohort_start_date AS date))) ASC,
        CASE WHEN m.measurement_date <= CAST(c.cohort_start_date AS date) THEN 0 ELSE 1 END ASC,
        m.value_as_number DESC                          -- 같은 날이면 큰 값
) AS ht
WHERE c.cohort_definition_id = @target_cohort_id;

--4.  weight 
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id, 
    c.cohort_start_date,
    4 AS covariate_id,
    ht.value_as_number AS covariate_value
INTO #cov_4
FROM @target_database_schema.@target_cohort_table AS c
OUTER APPLY (
    SELECT TOP (1)
        m.value_as_number,
        m.measurement_date,
        m.measurement_id
    FROM @cdm_database_schema.measurement AS m
    WHERE m.person_id = c.subject_id
      AND m.measurement_concept_id IN (3025315)         -- weight
      AND m.value_as_number IS NOT NULL
      -- Plausible range: NOT here. See the note on height above --
      -- features.csv (weight plausible_lower / plausible_upper) is the
      -- single source and 02 applies it.
      AND m.measurement_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
      AND m.measurement_date <= DATEADD(DAY,    7, CAST(c.cohort_start_date AS date))
    ORDER BY
        ABS(DATEDIFF(DAY, m.measurement_date, CAST(c.cohort_start_date AS date))) ASC,
        CASE WHEN m.measurement_date <= CAST(c.cohort_start_date AS date) THEN 0 ELSE 1 END ASC,
        m.value_as_number DESC                          -- 같은 날이면 큰 값
) AS ht
WHERE c.cohort_definition_id = @target_cohort_id;

--6. Myocardial infarction
;WITH mi_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 5
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    5 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_5
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN mi_concepts mi
            ON mi.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
    );


--7. PCI
;WITH pci_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 6
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    6 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_6
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.procedure_occurrence co
        INNER JOIN pci_concepts pci
            ON pci.concept_id = co.procedure_concept_id
        WHERE co.person_id = c.subject_id
          AND co.procedure_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.procedure_date <= CAST(c.cohort_start_date AS date)
    );

--8. CABG
;WITH cabg_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 7
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    7 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_7
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.procedure_occurrence co
        INNER JOIN cabg_concepts cabg
            ON cabg.concept_id = co.procedure_concept_id
        WHERE co.person_id = c.subject_id
          AND co.procedure_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.procedure_date <= CAST(c.cohort_start_date AS date)
    );
	

--9. Ischemic stroke
;WITH stroke_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 8
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    8 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_8
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN stroke_concepts st
            ON st.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
    );


--10. CKD
;WITH ckd_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 9
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    9 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_9
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN ckd_concepts ckd
            ON ckd.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
    );

-- 10. PAD
;WITH pad_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 10
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    10 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_10
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN pad_concepts pad
            ON pad.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
    );


-- 11. HTN
;WITH htn_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 11
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    11 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_11
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN htn_concepts htn
            ON htn.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
    );
        
-- 12. DM
;WITH dm_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 12
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date,
    12 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_12
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN dm_concepts dm
            ON dm.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
 );
        
-- 13. Prior statin  (BINARY)
--
-- 1 if the patient had ANY statin exposure starting in the 365 days
-- before index, 0 otherwise. The concept set is the single
-- covariate_id = 13 row of features.csv.
--
-- 261110 instead recorded the INTENSITY of the single most recent
-- statin prescription in the same window, on a 1/2/3 scale. Two
-- things were wrong with that:
--
--   * It was partly a deterministic function of the arm. The
--     monotherapy cohorts are new users of their own intensity, so a
--     high-intensity monotherapy patient structurally could not have
--     a prior high-intensity statin -- the cell was empty, and
--     high-intensity monotherapy is the reference level of the
--     treatment factor, so the main effect of "prior high-intensity
--     statin" was estimated from zero patients.
--
--   * It did not mean the same thing as the variable it was
--     harmonized against. RACING's Base_Statin is the therapy a
--     participant was ON at randomization; "intensity of the most
--     recent script within a year" includes people who stopped
--     months earlier. Any/none means the same thing in both sources.
--
-- A patient with no statin record gets no row here and is filled
-- with 0 by R/mergeFeatures.R.
-- #feature_concept_sets, not #feature_concepts: the former is the
-- RESOLVED set -- descendants already expanded and excluded concepts
-- already subtracted by the LEFT JOIN above -- and so it carries no
-- is_excluded column. Filtering on is_excluded = 0 here is both
-- invalid ("Invalid column name 'is_excluded'") and redundant.
WITH statin_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 13
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date,
    13 AS covariate_id,
    1 AS covariate_value
INTO #cov_13
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.drug_exposure AS de
        INNER JOIN statin_concepts AS sc
            ON sc.concept_id = de.drug_concept_id
        WHERE de.person_id = c.subject_id
          AND de.drug_exposure_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND de.drug_exposure_start_date <= DATEADD(DAY, -1, CAST(c.cohort_start_date AS date))
    );

-- 14. Prior ezetimibe  (BINARY, same window as prior statin)
--
-- 1 if the patient had ANY ezetimibe exposure starting in the 365
-- days before index, 0 otherwise.
--
-- 261110 asked a different and much narrower question: whether
-- ezetimibe was dispensed on EXACTLY the date of the selected prior
-- statin prescription. That made the observation window a function
-- of another covariate -- a patient with no prior statin had no
-- window at all and scored 0 whatever their real history -- and the
-- window differed by arm, because the arms differ in how many of
-- their patients had a prior statin.
--
-- The window is now fixed, independent of priorStatin, and the same
-- one the cohort washouts use, so a new-user cohort gives 0 for
-- every patient by construction.
-- Resolved set, so no is_excluded column -- see the note on
-- statin_concepts above.
WITH ezetimibe_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 14
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date,
    14 AS covariate_id,
    1 AS covariate_value
INTO #cov_14
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.drug_exposure AS de
        INNER JOIN ezetimibe_concepts AS ez
            ON ez.concept_id = de.drug_concept_id
        WHERE de.person_id = c.subject_id
          AND de.drug_exposure_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND de.drug_exposure_start_date <= DATEADD(DAY, -1, CAST(c.cohort_start_date AS date))
    );



-- 15. ACS
;WITH acs_concepts AS (
    SELECT DISTINCT concept_id
    FROM #feature_concept_sets
    WHERE covariate_id = 15
)
SELECT DISTINCT
    c.subject_id,
    c.cohort_definition_id,
    c.cohort_start_date, 
    15 AS covariate_id,     -- 원하는 id로 변경
    1  AS covariate_value
INTO #cov_15
FROM @target_database_schema.@target_cohort_table AS c
WHERE c.cohort_definition_id = @target_cohort_id
  AND EXISTS (
        SELECT 1
        FROM @cdm_database_schema.condition_occurrence co
        INNER JOIN acs_concepts htn
            ON htn.concept_id = co.condition_concept_id
        WHERE co.person_id = c.subject_id
          AND co.condition_start_date >= DATEADD(DAY, -365, CAST(c.cohort_start_date AS date))
          AND co.condition_start_date <= CAST(c.cohort_start_date AS date)
    );
    
    
