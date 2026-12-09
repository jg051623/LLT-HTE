-- ============================================================
-- GetLabUnits.sql
--
-- Every unit concept seen per lab with its count, and which one the
-- dominant-unit rule picked. Becomes labUnitSummary.csv, so the
-- choice stays checkable. Read once.
-- ============================================================
SELECT
    covariate_id,
    unit_concept_id,
    n,
    is_dominant
FROM #lab_units;
