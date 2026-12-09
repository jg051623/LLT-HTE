-- ============================================================
-- GetLabBaseline.sql
--
-- One row per episode per lab, read once after the lab loop. This is
-- the whole of what 261208 transfers for the labs -- the selection
-- already happened in CreateLabBaseline.sql.
-- ============================================================
SELECT
    covariate_id,
    cohort_definition_id,
    subject_id,
    cohort_start_date,
    measurement_date,
    value_as_number,
    unit_concept_id,
    n_measurements_same_day,
    days_before_index
FROM #lab_baseline;
