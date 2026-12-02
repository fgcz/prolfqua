# rOpenSci review checks: the tools the ropensci-review-bot runs on a submission (pkgcheck with srr, pkgstats and
# goodpractice: covr, cyclocomp, lintr, R CMD check). `make check` runs them after R CMD check and fails when pkgcheck
# reports a failing check; checks marked as optional (:eyes:) are printed but do not fail.
PKGCHECK_CMD := Rscript -e "chk <- pkgcheck::pkgcheck('.'); print(chk); \
  if (!attr(pkgcheck:::summarise_all_checks(chk), 'checks_okay')) quit(status = 1L)"

CHECK_CMD := Rscript -e "devtools::check()" && $(PKGCHECK_CMD)

.PHONY: pkgcheck

pkgcheck: document
	$(PKGCHECK_CMD)

help-package:
	@echo ""
	@echo "Package-specific:"
	@echo "  make pkgcheck         - run the rOpenSci review checks (pkgcheck; also part of make check)"
