SELECT DISTINCT
    cohort_definition_id,
    subject_id,
    cohort_start_date,
    cohort_end_date,
    outcome_id,
    measurement_id,
    measurement_concept_id,
    measurement_date,
    measurement_datetime,
    value_as_number,
    value_as_concept_id,
    unit_concept_id,
    range_low,
    range_high
FROM #outcome_lab;
