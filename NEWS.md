# metricT 0.2.2

* Two branch quantities extend the attainable-minimum diagnostic. `p_min` keeps its
  definition, the permutation probability of a complete reversal (|T| = 100 pp).
  `T_attain` is the largest |T| that occurs in the reference set, and `p_attain` the
  permutation probability of |T| >= `T_attain`, the smallest p-value attainable in
  the condition. They are returned by `metric_t()`, `mt_locate()` and
  `metric_t_trend()`, and `print()` notes conditions in which no complete reversal
  occurs.
* When a complete reversal occurs in the reference set (`T_attain = 100`),
  `p_attain` equals `p_min`, so results with many features are unchanged. The
  distinction matters when the grid of T is coarse: with K features T moves in steps
  of 100/K pp, and with very few features (for example two time intervals in a
  country panel) |T| = 100 may never occur. It became visible when Metric-T was
  applied beyond EEG, to international comparisons with two features.
* The SPSS syntax version (macro `!METRICT`, example and custom dialog) is now
  installed with the package: `system.file("spss", package = "metricT")`. It
  reports `p_min` as before; `T_attain` and `p_attain` are available in R.

# metricT 0.2.1

* New vignette, `vignette("metricT")`: when to use Metric-T, the input format,
  a worked analysis, how to read the output (including `p_min`), exact enumeration,
  the labelling space and covariate trends.
* `citation("metricT")` now returns the method paper (Kimura 2026,
  Neuroscience Informatics 6:100286).

# metricT 0.2.0

* `metric_t(exact = TRUE)`: complete enumeration of two-group label assignments;
  p-values, attainable minimum p and Westfall-Young adjustment are computed on the
  complete set.
* `mt_label_space()` and `mt_locate()`: Metric-T for every two-group labelling of
  the subjects (2^n - 2), with the effective number of independent features and the
  share of labellings showing a nominal reversal.
* `metric_t_trend()`: Metric-T for a continuous covariate, with exact permutation
  restricted to strata (for example recording sessions) and joint adjustment over
  several covariates.
* `mt_clean_epochs()`: linear detrending and peak-to-peak rejection of epochs.
* `mt_labelset()` / `mt_labelings()`: enumeration of labellings for ambiguous
  group membership.

# metricT 0.1.0

* First release: wPLI/MSC features, direction consistency, Metric-T with aligned
  permutations, Westfall-Young max-T, 'shiny' interface, readers for the feature
  files of the published Python pipeline.
