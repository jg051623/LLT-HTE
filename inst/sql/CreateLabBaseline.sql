-- ============================================================
-- CreateLabBaseline.sql
--
-- Picks ONE baseline value per episode for ONE lab, server side, and
-- appends it to #lab_baseline. Run once per lab by
-- R/createFeatures.R, for every target cohort at once.
--
-- REQUIRES #lab_concept_sets, #lab_baseline, #lab_funnel and
-- #lab_units, all built once per session by CreateConceptSets.sql.
--
-- WHY THIS EXISTS
--
-- Through 261207 the whole MEASUREMENT window was shipped to R and
-- R/selectBaselineLabs.R did the selection in dplyr. For a CDM-scale
-- MEASUREMENT table that is the slow step of the extraction, and
-- almost all of what it transfers is thrown away: the episode keeps
-- one value per lab, and a two-year window of lipid panels can hold
-- dozens of candidates per patient.
--
-- 261208 does the same five steps in the same order, in SQL, and
-- returns one row per episode:
--
--   1. numeric, positive, dated, inside the window
--   2. inside the plausible range from features.csv
--   3. dominant unit only
--   4. several measurements on one date -> their mean
--   5. the date closest to index
--
-- The order matters and is not arbitrary. The range comes before the
-- unit because the ranges in features.csv are conventional units
-- (mg/dL, %), so filtering first is what stops a non-conventional
-- unit from winning the count in step 3 -- the trap that the R
-- version's comments describe. Steps 4 and 5 are last because they
-- reduce to one row and must see only values that survived 1-3.
--
-- WHAT CHANGED BESIDES THE LOCATION
--
-- The window is @lab_window_days (365 in 261208, was 730). A
-- baseline lipid panel two years before the index prescription is
-- not a baseline; it is history. Narrowing it is also most of the
-- speed-up, because it is the predicate the index on
-- MEASUREMENT(person_id, measurement_date) can actually use.
--
-- NULL plausible bounds arrive as the sentinels -1e30 / 1e30 rather
-- than as a conditional block, so this file has one shape for every
-- lab. features.csv declares a range for all six, so the sentinels
-- are a fallback, not the normal path; R writes the real (possibly
-- NA) bounds into labCleaningSummary.csv.
-- ============================================================

IF OBJECT_ID('tempdb..#lab_stage', 'U') IS NOT NULL
    DROP TABLE #lab_stage;

-- ONE pass over MEASUREMENT. The range test is a FLAG, not a WHERE,
-- so the in-window and in-range counts both come off this table and
-- the funnel costs no extra scan.
SELECT
    c.cohort_definition_id,
    c.subject_id,
    CAST(c.cohort_start_date AS date) AS cohort_start_date,
    m.measurement_date,
    m.value_as_number,
    m.unit_concept_id,
    CASE
        WHEN m.value_as_number >= @plausible_lower
         AND m.value_as_number <= @plausible_upper
        THEN 1 ELSE 0
    END AS in_range
INTO #lab_stage
FROM @target_database_schema.@target_cohort_table AS c
INNER JOIN @cdm_database_schema.measurement AS m
    ON m.person_id = c.subject_id
INNER JOIN #lab_concept_sets AS lc
    ON lc.concept_id = m.measurement_concept_id
   AND lc.covariate_id = @lab_covariate_id
WHERE m.value_as_number IS NOT NULL
  AND m.value_as_number > 0
  AND m.measurement_date IS NOT NULL
  AND m.measurement_date >= DATEADD(DAY, -@lab_window_days, CAST(c.cohort_start_date AS date))
  AND m.measurement_date <= CAST(c.cohort_start_date AS date);

CREATE CLUSTERED INDEX idx_lab_stage
    ON #lab_stage (cohort_definition_id, subject_id, cohort_start_date, measurement_date);

-- ------------------------------------------------------------
-- Step 3. Dominant unit, decided on the in-range rows only
--
-- COALESCE to -1 so that "no unit recorded" is a unit like any
-- other and can win, which is what the R version did with its
-- "__NA__" key. The tie-break on unit_concept_id makes the choice
-- deterministic.
-- ------------------------------------------------------------
IF OBJECT_ID('tempdb..#lab_unit_counts', 'U') IS NOT NULL
    DROP TABLE #lab_unit_counts;

SELECT
    COALESCE(unit_concept_id, -1) AS unit_key,
    COUNT(*) AS n
INTO #lab_unit_counts
FROM #lab_stage
WHERE in_range = 1
GROUP BY COALESCE(unit_concept_id, -1);

INSERT INTO #lab_units (covariate_id, unit_concept_id, n, is_dominant)
SELECT
    @lab_covariate_id,
    CASE WHEN uc.unit_key = -1 THEN NULL ELSE uc.unit_key END,
    uc.n,
    CASE
        WHEN uc.unit_key = (
            SELECT TOP (1) unit_key FROM #lab_unit_counts
            ORDER BY n DESC, unit_key ASC
        ) THEN 1 ELSE 0
    END
FROM #lab_unit_counts AS uc;

-- ------------------------------------------------------------
-- Steps 5 then 4. The date closest to index FIRST, then the mean
-- of whatever sits on that date
--
-- Every row is already on or before cohort_start_date, so "closest
-- to index" is simply the latest date -- which is also how the R
-- version ordered it (desc(measurementDate) then slice_head).
--
-- The ORDER of these two steps is an optimisation, not a change of
-- answer. Averaging per date and then taking the latest date's
-- average gives the same number as taking the latest date and then
-- averaging it, because only one date survives per episode either
-- way. But the first order makes SQL Server do the expensive work on
-- the wrong set:
--
--   per-date mean first   GROUP BY over every staged row, producing
--                         one row per episode-DATE into an
--                         unindexed temp table, and then a window
--                         function over that table -- which has no
--                         index, so PARTITION BY ... ORDER BY needs
--                         a full SORT.
--
--   closest date first    one window pass over #lab_stage, which IS
--                         indexed on exactly
--                         (cohort_definition_id, subject_id,
--                          cohort_start_date, measurement_date) --
--                         the partition and order keys -- so the
--                         rank comes off an ordered index scan with
--                         no sort at all. The GROUP BY then runs on
--                         the handful of rows that share the latest
--                         date.
--
-- So this drops a tempdb materialisation, a sort, and an aggregate
-- over the whole staged set.
--
-- DENSE_RANK, not ROW_NUMBER. ROW_NUMBER would pick one arbitrary
-- row among several on the same latest date and the same-day mean
-- would be lost; DENSE_RANK gives 1 to every row sharing that date,
-- which is exactly the set step 4 has to average.
-- ------------------------------------------------------------
INSERT INTO #lab_baseline (
    covariate_id,
    cohort_definition_id,
    subject_id,
    cohort_start_date,
    measurement_date,
    value_as_number,
    unit_concept_id,
    n_measurements_same_day,
    days_before_index
)
SELECT
    @lab_covariate_id,
    r.cohort_definition_id,
    r.subject_id,
    r.cohort_start_date,
    r.measurement_date,
    AVG(r.value_as_number),
    MIN(r.unit_concept_id),
    COUNT(*),
    DATEDIFF(DAY, r.measurement_date, r.cohort_start_date)
FROM (
    SELECT
        s.cohort_definition_id,
        s.subject_id,
        s.cohort_start_date,
        s.measurement_date,
        s.value_as_number,
        s.unit_concept_id,
        DENSE_RANK() OVER (
            PARTITION BY s.cohort_definition_id, s.subject_id,
                         s.cohort_start_date
            ORDER BY s.measurement_date DESC
        ) AS date_rank
    FROM #lab_stage AS s
    WHERE s.in_range = 1
      AND COALESCE(s.unit_concept_id, -1) = (
            SELECT TOP (1) unit_key FROM #lab_unit_counts
            ORDER BY n DESC, unit_key ASC
          )
) AS r
WHERE r.date_rank = 1
GROUP BY
    r.cohort_definition_id,
    r.subject_id,
    r.cohort_start_date,
    r.measurement_date;

-- ------------------------------------------------------------
-- The funnel, off the staged table rather than a second scan
-- ------------------------------------------------------------
INSERT INTO #lab_funnel (
    covariate_id,
    window_days,
    plausible_lower,
    plausible_upper,
    dominant_unit_concept_id,
    n_in_window,
    n_in_range,
    n_in_dominant_unit,
    n_episode_days,
    n_episodes
)
SELECT
    @lab_covariate_id,
    @lab_window_days,
    @plausible_lower,
    @plausible_upper,
    (
        SELECT CASE WHEN unit_key = -1 THEN NULL ELSE unit_key END
        FROM (
            SELECT TOP (1) unit_key FROM #lab_unit_counts
            ORDER BY n DESC, unit_key ASC
        ) AS d
    ),
    (SELECT COUNT(*) FROM #lab_stage),
    (SELECT COUNT(*) FROM #lab_stage WHERE in_range = 1),
    (
        SELECT COUNT(*) FROM #lab_stage AS s
        WHERE s.in_range = 1
          AND COALESCE(s.unit_concept_id, -1) = (
                SELECT TOP (1) unit_key FROM #lab_unit_counts
                ORDER BY n DESC, unit_key ASC
              )
    ),
    -- Distinct episode-dates among the rows that reached step 5.
    -- This used to be COUNT(*) on #lab_same_day, which no longer
    -- exists; counting the groups directly off #lab_stage is the
    -- same number and costs one aggregate over an indexed table
    -- rather than keeping a materialised copy alive for it.
    (
        SELECT COUNT(*) FROM (
            SELECT 1 AS one
            FROM #lab_stage AS s
            WHERE s.in_range = 1
              AND COALESCE(s.unit_concept_id, -1) = (
                    SELECT TOP (1) unit_key FROM #lab_unit_counts
                    ORDER BY n DESC, unit_key ASC
                  )
            GROUP BY s.cohort_definition_id, s.subject_id,
                     s.cohort_start_date, s.measurement_date
        ) AS d
    ),
    -- Episodes that ended up with a baseline. Read off the rows this
    -- lab just inserted, so it is the count that actually matters
    -- and not a proxy for it.
    (
        SELECT COUNT(*) FROM #lab_baseline
        WHERE covariate_id = @lab_covariate_id
    );

TRUNCATE TABLE #lab_stage;
DROP TABLE #lab_stage;

TRUNCATE TABLE #lab_unit_counts;
DROP TABLE #lab_unit_counts;
