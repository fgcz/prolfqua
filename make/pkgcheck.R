# The rOpenSci review checks, as the ropensci-review-bot runs them: pkgcheck with srr, pkgstats and goodpractice
# (covr, cyclocomp, lintr, R CMD check). Prints the full report; exits with status 1 when pkgcheck reports a failing
# check. Checks marked as optional (:eyes:) are printed but do not fail. Used by `make pkgcheck`, `make check` and the
# pkgcheck GitHub workflow.
chk <- pkgcheck::pkgcheck(".")
print(chk)
if (!attr(pkgcheck:::summarise_all_checks(chk), "checks_okay")) {
  quit(status = 1L)
}
