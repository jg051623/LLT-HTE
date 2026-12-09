WITH cohort AS (
  SELECT
      t.*,
      ROW_NUMBER() OVER (
        PARTITION BY t.cohort_definition_id, t.subject_id
        ORDER BY t.cohort_start_date ASC, t.cohort_end_date ASC
      ) AS row_num
  FROM @target_database_schema.@target_cohort_table t
)
SELECT *
FROM cohort;
