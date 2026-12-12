# One thread of the compiled likelihood in every test file, restored after
# the last test.
#
# An option set at the top level of a test file stays set for the files run
# after it in the same R session, and for the session itself. Setting it here
# keeps one thread count for
# every file, whatever the order and whether a file is run alone, and
# teardown_env() restores the value the session had. Without the option the
# compiled likelihood takes two threads outside R CMD check; one thread keeps
# a test run on several workers within one core per worker on a shared
# machine. Under R CMD check the package uses
# one thread by default, so the CRAN-mode run is the same as before.
# A value set by the user before the tests is respected.
if (is.null(getOption("PanelAI.threads")))
  withr::local_options(list(PanelAI.threads = 1L), .local_envir = testthat::teardown_env())
