IF OBJECT_ID('tempdb..#outcome_concepts', 'U') IS NOT NULL
    DROP TABLE #outcome_concepts;

CREATE TABLE #outcome_concepts (
    outcome_id INT NOT NULL,
    outcome_value FLOAT NULL,
    concept_id BIGINT NOT NULL,
    is_excluded INT NOT NULL
);

INSERT INTO #outcome_concepts (
    outcome_id,
    outcome_value,
    concept_id,
    is_excluded
)
VALUES
@outcome_concept_rows;

IF OBJECT_ID('tempdb..#outcome_concept_sets', 'U') IS NOT NULL
    DROP TABLE #outcome_concept_sets;

;WITH included_concepts AS (
    SELECT DISTINCT
        oc.outcome_id,
        oc.outcome_value,
        c.concept_id
    FROM #outcome_concepts AS oc
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = oc.concept_id
    WHERE oc.is_excluded = 0

    UNION

    SELECT DISTINCT
        oc.outcome_id,
        oc.outcome_value,
        c.concept_id
    FROM #outcome_concepts AS oc
    INNER JOIN @vocabulary_database_schema.concept_ancestor AS ca
        ON ca.ancestor_concept_id = oc.concept_id
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = ca.descendant_concept_id
    WHERE oc.is_excluded = 0
      AND c.invalid_reason IS NULL
),
excluded_concepts AS (
    SELECT DISTINCT
        oc.outcome_id,
        oc.outcome_value,
        c.concept_id
    FROM #outcome_concepts AS oc
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = oc.concept_id
    WHERE oc.is_excluded = 1

    UNION

    SELECT DISTINCT
        oc.outcome_id,
        oc.outcome_value,
        c.concept_id
    FROM #outcome_concepts AS oc
    INNER JOIN @vocabulary_database_schema.concept_ancestor AS ca
        ON ca.ancestor_concept_id = oc.concept_id
    INNER JOIN @vocabulary_database_schema.concept AS c
        ON c.concept_id = ca.descendant_concept_id
    WHERE oc.is_excluded = 1
      AND c.invalid_reason IS NULL
)
SELECT DISTINCT
    I.outcome_id,
    I.outcome_value,
    I.concept_id
INTO #outcome_concept_sets
FROM included_concepts AS I
LEFT JOIN excluded_concepts AS E
    ON E.outcome_id = I.outcome_id
   AND (
        E.outcome_value = I.outcome_value
        OR (E.outcome_value IS NULL AND I.outcome_value IS NULL)
   )
   AND E.concept_id = I.concept_id
WHERE E.concept_id IS NULL;

IF OBJECT_ID('tempdb..#outcome_lab', 'U') IS NOT NULL
    DROP TABLE #outcome_lab;

SELECT
    c.cohort_definition_id,
    c.subject_id,
    c.cohort_start_date,
    c.cohort_end_date,
    1 AS outcome_id,
    m.measurement_id,
    m.measurement_concept_id,
    m.measurement_date,
    m.measurement_datetime,
    m.value_as_number,
    m.value_as_concept_id,
    m.unit_concept_id,
    m.range_low,
    m.range_high
INTO #outcome_lab
FROM @target_database_schema.@target_cohort_table AS c
INNER JOIN @cdm_database_schema.measurement AS m
    ON m.person_id = c.subject_id
INNER JOIN #outcome_concept_sets AS ocs
    ON ocs.outcome_id = 1
   AND ocs.concept_id = m.measurement_concept_id
WHERE c.cohort_definition_id = @target_cohort_id
  AND m.measurement_date >= CAST(c.cohort_start_date AS date);
