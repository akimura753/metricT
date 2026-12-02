## Submission
This is an update of metricT from 0.2.0 (on CRAN) to 0.2.2.

## Changes since 0.2.0
* 0.2.1: new vignette; `citation("metricT")` returns the method paper.
* 0.2.2: two additional output columns, `T_attain` and `p_attain`, in
  `metric_t()`, `mt_locate()` and `metric_t_trend()`. They extend the existing
  attainable-minimum diagnostic (`p_min`) to designs with very few features, in
  which a complete reversal (|T| = 100 pp) may not occur in the reference set.
  Existing columns and their definitions are unchanged, so the update is
  backward compatible. See NEWS.md.
  The companion SPSS syntax files are now installed under inst/spss (plain text
  syntax and one small custom-dialog file; nothing is executed by R).

## Test environments
* Ubuntu 24.04, R 4.3.3 (local): R CMD check --as-cran

## R CMD check results
0 errors | 0 warnings | 0 notes on the package itself.
(The local machine has no internet time server and no HTML Tidy, which gave the
two environment notes "unable to verify current time" and "no command 'tidy'
found".)

## Reverse dependencies
None.

## Notes for the reviewer
* The reference in DESCRIPTION is the published description of the method:
  Kimura (2026) <doi:10.1016/j.neuri.2026.100286>.
* Functions with a `seed` argument call set.seed() only with the value supplied
  through that argument, so that Monte Carlo p-values are reproducible; exact
  (enumerated) tests do not use the random number generator.
