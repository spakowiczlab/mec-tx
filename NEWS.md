<!--
NEWS.md: changelog for the mectx package.
It lists what changed in each release, newest first, so users can see what is
new and whether results from an older version may differ. View it in R with
news(package = "mectx").
-->

# mectx 1.2.0

## New functions

* `select_optimal_clustering()` chooses the number of clusters (k) for
  treatment-sequence clustering by comparing candidate k values, using
  DTW/TWED sequence distances. This code was previously kept in the
  MEC-TX manuscript repository and is now part of the package.
* `build_sequences_from_encoded()` and `build_distance_matrix()` build the
  treatment sequences and the distance matrix used by the clustering step.
* `n_twins_purity_check()` is a new internal helper (not exported) that checks
  twin counts against the purity threshold.

## Changes to existing functions

* `tx_lines()` has been upgraded. Lines of therapy are now assigned with a rule
  hierarchy that handles adjuvant treatment, labelled lines, and annotated
  treatment changes, with a fallback when no rule applies. New arguments:
  `line_rule`, `follow_label`, `label_over_adjuvant`, `fallback`, `other_blocks`,
  `max_gap`, `match_tolerance`, `ann_change_col`, `ann_surgery_col`,
  `ann_stop_col` and `time_zero`. The output gains `line_reason` (why each line
  was assigned) and `n_lines_observed`. `max_gap` is user-selected and off by
  default. Line assignments for some patients may differ from 1.1.1.
* `tx_focus_dt()` now warns when the purity threshold is relaxed.

## Dependencies

* New imports: cluster, mclust.
* New suggests: kernlab.

## Documentation and tests

* New vignette, `mectx-workflow`, walking through the full workflow. It replaces
  the endometrial treatment analysis vignette.
* Added tests covering `tx_lines()` and the k-selection functions.

# mectx 1.1.1

* Synthetic examples and fixes following CRAN review.
