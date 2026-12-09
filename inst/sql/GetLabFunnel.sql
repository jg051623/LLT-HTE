-- ============================================================
-- GetLabFunnel.sql
--
-- One row per lab: how many measurements each step removed, and
-- which unit won. Becomes labCleaningSummary.csv. Read once.
-- ============================================================
SELECT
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
FROM #lab_funnel;
