# rOpenSci review checks: the tools the ropensci-review-bot runs on a submission (make/pkgcheck.R). `make check` runs
# them after R CMD check and fails when pkgcheck reports a failing check.
PKGCHECK_CMD := Rscript make/pkgcheck.R

CHECK_CMD := Rscript -e "devtools::check()" && $(PKGCHECK_CMD)

.PHONY: pkgcheck

pkgcheck: document
	$(PKGCHECK_CMD)

help-package:
	@echo ""
	@echo "Package-specific:"
	@echo "  make pkgcheck         - run the rOpenSci review checks (pkgcheck; also part of make check)"
