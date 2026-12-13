## Submission

This is a first submission of PanelAI (version 0.2.0).

PanelAI provides estimators for panel data with copula dependence and
endogenous regressors: classical linear benchmarks (Model A), a multivariate
copula panel regression for outcomes of mixed type with correlated random
effects (Model B), a dynamic copula panel that separates state dependence,
heterogeneity and serial dependence (Model C), and a copula control function
for one endogenous regressor (Model D).

## Test environments

* Windows 11 (maintainer's machine, R 4.6.2 ucrt, Rtools45):
  `R CMD check --as-cran` on the submitted tarball with remote incoming
  checks: 0 errors, 0 warnings, 2 notes (New submission; one local note,
  see below). The submitted tarball was built from a clean clone of the
  GitHub repository. Installed in a temporary library (13 December 2026):
  complete test suite with `NOT_CRAN = "true"`, 49 test files, 14,799
  expectations, 0 failures, 0 errors, 0 warnings, 0 skipped; tests in CRAN
  mode (`NOT_CRAN` unset), 49 test files, 5,850 expectations, 0 failures,
  0 errors, 222 skipped.
* GitHub Actions, `R CMD check` with `NOT_CRAN = "true"` (complete test
  suite): Windows (R release, devel, oldrel-1), macOS arm64 (R release,
  oldrel-1) and Ubuntu (R release, devel, oldrel-1): all passed.
* win-builder, R-release (4.6.2) and R-devel (2026-12-12 r91071):
  1 note each (New submission; possibly misspelled words; one URL, see
  below).
* macOS builder (R release, arm64): Status OK.

## R CMD check results

0 errors | 0 warnings | 1 note on win-builder.

* `checking CRAN incoming feasibility ... NOTE`, `New submission`: this is
  a first submission. The note also lists:
  * Possibly misspelled words in DESCRIPTION: they are proper names
    (Fiebig, Gunawan, Hausman, Heckman, Kohn, Mundlak, Niankara, Pesaran,
    Wooldridge), terms of the field (endogeneity, exogeneity) and "et al."
    in a citation.
  * `https://ieeexplore.ieee.org/document/11450624` (in `inst/CITATION`)
    returned status 202 ("Accepted") to the automated check. The page is
    valid; the publisher's site answers automated requests this way. The
    citation also gives the DOI 10.1109/GCET68529.2025.11450624.

* On the maintainer's machine only: `checking for detritus in the temp
  directory ... NOTE`, `'lastMiKTeXException'`. The file is written by the
  local MiKTeX installation while the PDF manual is built; it is not
  created by the package and does not appear on win-builder.

The URL and BugReports fields point to
<https://github.com/brassbe1982/PanelAI>.

## Timing

On win-builder the check took 343 seconds (R-release) and 389 seconds
(R-devel), with installation 102 seconds. On the maintainer's machine,
`R CMD check --as-cran --no-manual` took about 150 seconds, tests about 45
seconds. Forty-eight test blocks that take more than one second each call
`testthat::skip_on_cran()`, and so does one block that fits small models on
two threads; they run when `NOT_CRAN` is `"true"` and pass.

Four tests were made independent of the platform's floating point after the
first GitHub Actions run (macOS arm64, Ubuntu); the package code did not
change. The compiled copula kernel is compared with the R reference relative
to max(1, |value|) instead of absolutely, with the same tolerances. The
1300-digit reference values are read as mantissa times a power of ten,
because R's own conversion loses five digits below 1e-289 where long double
is double. The compiled and R small-rectangle probabilities are compared at
the same normal scores of the cell limits. A test data set gets its 0/1
regressor from a fixed count of ones instead of a search whose length
depended on the platform.

## Other

* Compiled code: C++ through Rcpp (LinkingTo: Rcpp), with optional OpenMP
  (`SHLIB_OPENMP_CXXFLAGS` in `src/Makevars`). Under `R CMD check` the
  compiled likelihood uses one thread by default and never more than two:
  the examples use one, and the tests use one except one block that asks for
  two. Outside `R CMD check` the default is two threads. The number of
  threads is set by `options(PanelAI.threads = )` or the argument `threads`
  (for `panel_mcopula()`, `control$threads`).
* Imports: stats, utils, splines, Rcpp. Packages in Suggests are used in the
  tests, each time behind `skip_if_not_installed()` or `requireNamespace()`
  (withr, which testthat imports, in the test set-up); numDeriv also in two
  optional numerical-derivative paths of the package behind
  `requireNamespace()`; jsonlite only in a validation script under
  `inst/validation` (behind `requireNamespace()`), not in the tests. The test
  suite was also run in CRAN mode in a library that holds testthat and its
  dependencies but none of plm, sandwich, numDeriv, mvtnorm, lme4, censReg
  and ordinal: 0 failures, 0 errors (the blocks that need these packages are
  skipped).
* Every exported function has an example that runs; `\donttest{}` is used
  for the parts of nine examples that take longer (full maximum likelihood,
  vine integrals, profile likelihood). No `\dontrun{}`.
* Nothing is written outside `tempdir()`; no internet access.
* The package has no vignette; the methods are described in the help pages
  and in an article in preparation for the Journal of Statistical Software.

## Downstream dependencies

None (new package).
