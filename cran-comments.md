## Submission

This update fixes the test failures that CRAN reports for 0.1.0 under
"Additional issues: noLD" (R built with `--disable-long-double`).

The failing tests compare `geomean_tobit()` with reference estimates from
`survival::survreg()`. There, `stats::optim()` (L-BFGS-B), working from a
finite-difference gradient, stopped with `ABNORMAL_TERMINATION_IN_LNSRCH`,
depending on the last bits of floating-point rounding, and the fit returned
`NA`. The package now gives `optim()` the analytic gradient of the
log-likelihood, and those tests pass without long doubles (see below).

It is submitted five days after 0.1.0 to fix that check issue, which explains
the "Days since last update" NOTE. The release also adds interval censoring
to `mean_tobit()` and `geomean_tobit()` (see NEWS.md).

## Test environments

* R-devel (2026-12-04 r91029) built with `--disable-long-double`, in the
  R-hub `nold` container: `R CMD check`, with all tests passing
* Ubuntu Linux, R 4.6.2 (`rocker/verse` container): `R CMD check --as-cran`
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release,
  and oldrel-1 through oldrel-4)

## R CMD check results

0 errors | 0 warnings | 1 note

* Days since last update: 5 (explained above).
