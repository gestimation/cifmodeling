# cifmodeling 1.2.7

## Check results

The source tarball was built on Windows with R 4.6.2 and checked on Windows
with `R CMD check --as-cran`.

* R 4.6.2: 0 errors, 0 warnings, 0 notes.
* R-devel (r91109): 0 errors, 0 warnings, 1 note for example timing.
  Four examples exceeded 5 seconds during the full check. The generated example
  script ran separately against the same installed package on R-devel, with every
  example completing in at most 1.42 seconds.

The remote part of the incoming checks and the network clock check were disabled
after those services failed to respond.

## Changes since 1.2.4

* Fixed the `modelsummary::msummary()` warning in the CRAN checks for 1.2.4
  by providing a `parameters` method for `polyreg` models.
* `ciftest(test = "m")` selects MaxCombo and warns about the change from the
  quadratic-form test in 1.2.4. `NEWS.md` documents how to reproduce the 1.2.4
  weighting directions.
* `cifreport()` writes files only when the caller supplies output paths.
* `cifcurve()` and `cifplot()` support interval-censored outcomes with known
  event types.
* The Gallery vignette generates its plots when rebuilt from the source tarball.
