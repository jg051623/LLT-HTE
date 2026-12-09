-- ============================================================
-- CreateConceptSets.sql
--
-- Builds the resolved concept sets ONCE per session, before the
-- cohort loop in R/createFeatures.R.
--
-- Nothing here depends on a cohort. The sets are a function of
-- inst/settings/features.csv alone, yet CreateFeatures.sql used to
-- rebuild them on every pass -- 16 cohorts x 2 expansions for the
-- features, plus 16 x 6 x 2 for the labs, where 14 distinct
-- expansions are all that is needed. The descendant expansion over
-- the statin ingredient list is the expensive one: 44 ingredients
-- become thousands of drug concepts through CONCEPT_ANCESTOR.
--
-- Produces two temp tables, which live for the session and are read
-- by CreateFeatures.sql and GetLabs.sql:
--
--   #feature_concept_sets (covariate_id, covariate_value, concept_id)
--   #lab_concept_sets     (covariate_id, concept_id)
--
-- Both are already RESOLVED -- descendants expanded, excluded
-- concepts subtracted -- so neither carries an is_excluded column
-- and neither should be filtered on one.
-- ============================================================


IF OBJECT_ID('tempdb..#feature_concepts', 'U') IS NOT NULL
    DROP TABLE #feature_concepts;

CREATE TABLE #feature_concepts (
    covariate_id INT NOT NULL,
    covariate_value FLOAT NULL,
    concept_id BIGINT NOT NULL,
    is_excluded INT NOT NULL
);

INSERT INTO #feature_concepts (
    covariate_id,
    covariate_value,
    concept_id,
    is_excluded
)
VALUES
@feature_concept_rows;


IF OBJECT_ID('tempdb..#feature_concept_sets', 'U') IS NOT NULL
    DROP TABLE #feature_concept_sets;

;WITH included_concepts AS (
    SELECT DISTINCT
        fc.covariate_id,
        fc.covariate_value,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = fc.concept_id
    WHERE fc.is_excluded = 0

    UNION

    SELECT DISTINCT
        fc.covariate_id,
        fc.covariate_value,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept_ancestor AS ca
        ON ca.ancestor_concept_id = fc.concept_id
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = ca.descendant_concept_id
    WHERE fc.is_excluded = 0
      AND c.invalid_reason IS NULL
),
excluded_concepts AS (
    SELECT DISTINCT
        fc.covariate_id,
        fc.covariate_value,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = fc.concept_id
    WHERE fc.is_excluded = 1

    UNION

    SELECT DISTINCT
        fc.covariate_id,
        fc.covariate_value,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept_ancestor AS ca
        ON ca.ancestor_concept_id = fc.concept_id
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = ca.descendant_concept_id
    WHERE fc.is_excluded = 1
      AND c.invalid_reason IS NULL
)
SELECT DISTINCT
    I.covariate_id,
    I.covariate_value,
    I.concept_id
INTO #feature_concept_sets
FROM included_concepts AS I
LEFT JOIN excluded_concepts AS E
    ON E.covariate_id = I.covariate_id
   AND (
        E.covariate_value = I.covariate_value
        OR (E.covariate_value IS NULL AND I.covariate_value IS NULL)
   )
   AND E.concept_id = I.concept_id
WHERE E.concept_id IS NULL;

-- An index, because this table is read 12 times per cohort -- 192
-- times over the 16 cohorts -- and the prior-statin and
-- prior-ezetimibe blocks join thousands of descendant drug concepts
-- out of it into DRUG_EXPOSURE. Unindexed, every one of those reads
-- scans the whole set and the EXISTS has to hash it; with the index
-- the covariate_id is a seek and the concept_id a lookup.
--
-- This is the one that matters. The 44 statin ingredients in
-- features.csv expand to thousands of drug concepts, which is real
-- work that the pre-fix version never did because it crashed on
-- #cov_13 before reaching it.
CREATE CLUSTERED INDEX idx_feature_concept_sets
    ON #feature_concept_sets (covariate_id, concept_id);


-- ------------------------------------------------------------
-- Lab concept sets, all labs at once.
--
-- Same resolution as above, but keyed by covariate_id only: a lab
-- has no covariate_value. GetLabs.sql then selects its own lab with
-- a single equality instead of re-deriving the set.
-- ------------------------------------------------------------
IF OBJECT_ID('tempdb..#lab_concept_sets', 'U') IS NOT NULL
    DROP TABLE #lab_concept_sets;

;WITH lab_included AS (
    SELECT DISTINCT
        fc.covariate_id,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = fc.concept_id
    WHERE fc.is_excluded = 0
      AND fc.covariate_id IN (@lab_covariate_ids)

    UNION

    SELECT DISTINCT
        fc.covariate_id,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept_ancestor AS ca
        ON ca.ancestor_concept_id = fc.concept_id
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = ca.descendant_concept_id
    WHERE fc.is_excluded = 0
      AND fc.covariate_id IN (@lab_covariate_ids)
      AND c.invalid_reason IS NULL
),
lab_excluded AS (
    SELECT DISTINCT
        fc.covariate_id,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = fc.concept_id
    WHERE fc.is_excluded = 1
      AND fc.covariate_id IN (@lab_covariate_ids)

    UNION

    SELECT DISTINCT
        fc.covariate_id,
        c.concept_id
    FROM #feature_concepts AS fc
    INNER JOIN @vocabulary_database_schema.concept_ancestor AS ca
        ON ca.ancestor_concept_id = fc.concept_id
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = ca.descendant_concept_id
    WHERE fc.is_excluded = 1
      AND fc.covariate_id IN (@lab_covariate_ids)
      AND c.invalid_reason IS NULL
)
SELECT DISTINCT
    I.covariate_id,
    I.concept_id
INTO #lab_concept_sets
FROM lab_included AS I
LEFT JOIN lab_excluded AS E
    ON E.covariate_id = I.covariate_id
   AND E.concept_id = I.concept_id
WHERE E.concept_id IS NULL;

-- A clustered index, because GetLabs.sql joins measurement to this
-- on (covariate_id, concept_id) six times over the whole cohort.
CREATE CLUSTERED INDEX idx_lab_concept_sets
    ON #lab_concept_sets (covariate_id, concept_id);


-- ------------------------------------------------------------
-- Accumulators for the lab baseline
--
-- 261208 selects each lab's baseline value in SQL instead of
-- shipping every measurement to R. CreateLabBaseline.sql appends one
-- row per episode into #lab_baseline and one row per lab into
-- #lab_funnel; R reads each of them once, at the end.
--
-- Created here because this file already runs exactly once per
-- session, before the loops.
-- ------------------------------------------------------------
IF OBJECT_ID('tempdb..#lab_baseline', 'U') IS NOT NULL
    DROP TABLE #lab_baseline;

CREATE TABLE #lab_baseline (
    covariate_id INT NOT NULL,
    cohort_definition_id INT NOT NULL,
    subject_id BIGINT NOT NULL,
    cohort_start_date DATE NOT NULL,
    measurement_date DATE NOT NULL,
    value_as_number FLOAT NOT NULL,
    unit_concept_id INT NULL,
    n_measurements_same_day INT NOT NULL,
    days_before_index INT NOT NULL
);

IF OBJECT_ID('tempdb..#lab_funnel', 'U') IS NOT NULL
    DROP TABLE #lab_funnel;

-- The audit trail the move into SQL would otherwise destroy: how many
-- measurements each filter removed, per lab. R turns this into
-- labCleaningSummary.csv.
CREATE TABLE #lab_funnel (
    covariate_id INT NOT NULL,
    window_days INT NOT NULL,
    plausible_lower FLOAT NULL,
    plausible_upper FLOAT NULL,
    dominant_unit_concept_id INT NULL,
    n_in_window INT NOT NULL,
    n_in_range INT NOT NULL,
    n_in_dominant_unit INT NOT NULL,
    n_episode_days INT NOT NULL,
    n_episodes INT NOT NULL
);

IF OBJECT_ID('tempdb..#lab_units', 'U') IS NOT NULL
    DROP TABLE #lab_units;

-- Every unit seen per lab, with its count, so the dominant-unit
-- choice stays checkable rather than being a number R has to trust.
CREATE TABLE #lab_units (
    covariate_id INT NOT NULL,
    unit_concept_id INT NULL,
    n INT NOT NULL,
    is_dominant INT NOT NULL
);
