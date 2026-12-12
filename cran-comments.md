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
  `R CMD check --as-cran --no-manual` on the submitted tarball, with the
  incoming checks run without internet access
  (`_R_CHECK_CRAN_INCOMING_REMOTE_=false`): 0 errors, 0 warnings, 0 notes
  (Status: OK). With the PDF manual: 0 errors, 0 warnings, 1 note (local,
  see below).
  On the submitted tarball installed in a temporary library (12 December
  2026): complete test suite with `NOT_CRAN = "true"`, 49 test files,
  14,790 expectations, 0 failures, 0 errors, 0 warnings, 0 skipped; tests in
  CRAN mode (`NOT_CRAN` unset), 49 test files, 5,841 expectations,
  0 failures, 0 errors, 222 skipped.
* GitHub Actions (Windows, macOS and Ubuntu with R release, devel and
  oldrel-1): [to be filled in when the final run has passed].
* win-builder, R-devel and R-release: [not run yet].
* macOS builder: [not run yet].

## R CMD check results

0 errors | 0 warnings | 0 notes on the maintainer's machine with
`--no-manual` (1 local note with the PDF manual); expected on CRAN: 1 note
(new submission).

* `checking CRAN incoming feasibility ... NOTE`, `New submission`: expected;
  this is a first submission. [To be confirmed by win-builder. The local
  check was run without internet access, so this note and the URL checks
  were not produced locally.]

* `checking for detritus in the temp directory ... NOTE`,
  `'lastMiKTeXException'`: local only. The file is written by the MiKTeX
  installation of the check machine while the PDF manual is built; it is not
  created by the package. With `--no-manual` the status is OK.

Words in DESCRIPTION that a spell checker may flag are proper names
(Fiebig, Gunawan, Kohn, Mundlak, Niankara, Pesaran, Wooldridge) or terms of
the field (copula, probit, Tobit).

The URL and BugReports fields point to
<https://github.com/brassbe1982/PanelAI>.

## Timing

On the maintainer's machine, `R CMD check --as-cran --no-manual` of the
submitted tarball took 152 seconds: installation with compilation 30
seconds, examples with `--run-donttest` 24 seconds, tests 44 seconds. Forty-eight test blocks
that take more than one second each call `testthat::skip_on_cran()`, and so
does one block that fits small models on two threads; they run when
`NOT_CRAN` is `"true"` and pass.

Four tests were made independent of the platform's floating point after
the first GitHub Actions run (macOS arm64, Ubuntu); the package code did not
change. The compiled copula kernel is compared with the R reference
relative to max(1, |value|) instead of absolutely, with the same
tolerances. The 1300-digit reference values are read as mantissa times a
power of ten, because R's own conversion loses five digits below 1e-289
where long double is double. The compiled and R small-rectangle
probabilities are compared at the same normal scores of the cell limits.
A test data set gets its 0/1 regressor from a fixed count of ones instead
of a search whose length depended on the platform.

## Other

* Compiled code: C++ through Rcpp (LinkingTo: Rcpp), with optional OpenMP
  (`SHLIB_OPENMP_CXXFLAGS` in `src/Makevars`). Under `R CMD check` the
  compiled likelihood uses one thread by default and never more than two:
  the examples use one, and the tests use one except one block that asks for
  two. Outside `R CMD check` the default is two threads. The number of
  threads is set by `options(PanelAI.threads = )` or the
  argument `threads` (for `panel_mcopula()`, `control$threads`).
* Imports: stats, utils, splines, Rcpp. Packages in Suggests are used in the
  tests, each time behind `skip_if_not_installed()` or
  `requireNamespace()` (withr, which testthat imports, in the test set-up);
  numDeriv also in two optional numerical-derivative paths of the package
  behind `requireNamespace()`; jsonlite only in a validation script under
  `inst/validation` (behind `requireNamespace()`), not in the tests. The test suite was also run in CRAN mode in a
  library that holds testthat and its dependencies but none of plm,
  sandwich, numDeriv, mvtnorm, lme4, censReg and ordinal: 0 failures, 0
  errors, 5,319 expectations (an earlier build of the release sources; the blocks that need these packages are
  skipped).
* Every exported function has an example that runs; `\donttest{}` is used
  for the parts of nine examples that take longer (full maximum likelihood,
  vine integrals, profile likelihood). No `\dontrun{}`.
* Nothing is written outside `tempdir()`; no internet access.
* The package has no vignette; the methods are described in the help pages
  and in an article in preparation for the Journal of Statistical Software.
* `NEWS.md` describes the release for users. The record of the development
  versions is kept in the maintainer's development repository (top-level
  `NEWS-dev.md`, listed in `.Rbuildignore`); it is not part of the tarball.

## Downstream dependencies

None (new package).
