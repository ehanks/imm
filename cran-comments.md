# cran-comments

## R CMD check results

`R CMD check --as-cran` (R 4.6.0 ucrt, Windows 11, local check):

0 errors | 0 warnings | 1 note

* This is a new submission.

## Downstream dependencies

None (new submission).

## Other notes

* Examples: functions whose example would need a full real-world
  telemetry + citizen-science dataset (large, not bundled with the
  package) or a multi-minute model fit are documented with `\dontrun{}`
  examples that point to the package vignettes, which walk through the
  full pipelines end-to-end on real data. All other exported functions
  have small, fast, self-contained runnable examples using simulated
  data.

* Vignettes: the package ships 7 vignettes as pre-built HTML (via
  `R.rsp::asis`, `VignetteBuilder: R.rsp`) rather than being rebuilt from
  source at install/check time, since they are developed against real
  telemetry and eBird data files that are too large to bundle with the
  package and are not needed to build/check it.
