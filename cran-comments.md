# cifmodeling 1.2.8

## Resubmission

The incoming checks for 1.2.7 passed on Windows. The Debian pretest failed two
tests in `test-cifcurve-interval.R` because the standard PDF device could not
encode the Unicode glyph used to mark strata in the risk and estimate tables.

This version uses vector point symbols for squares, circles, and triangles and
plain ASCII `NA` for unavailable estimates. The interval plotting tests use
the base PDF device with an explicit ISO Latin-1 encoding. On Windows R-devel,
both original errors reproduced with `R_DEFAULT_DEVICE=pdf` and
`_R_CHECK_MBCS_CONVERSION_FAILURE_=true`. The interval tests pass with the
same settings after the fix.

## Check results

The 1.2.8 source tarball was built with R 4.6.2 and checked on Windows with
R-devel (r91109) using `R CMD check --as-cran`, the base PDF device, and
strict PDF character conversion. The check reported 0 errors, 0 warnings,
and 0 notes. The tests recorded 2,941 passes and 41 skips. The remote
incoming and network clock checks were disabled for the local run.

## Other changes since 1.2.4

* Fixed the `modelsummary::msummary()` warning in the CRAN checks for 1.2.4
  by providing a `parameters` method for `polyreg` models.
* `ciftest(test = "m")` selects MaxCombo and warns about the change from the
  quadratic-form test in 1.2.4. `NEWS.md` documents how to reproduce the 1.2.4
  weighting directions.
* `cifreport()` writes files only when the caller supplies output paths.
* `cifcurve()` and `cifplot()` support interval-censored outcomes with known
  event types.
* The Gallery vignette generates its plots when rebuilt from the source tarball.
