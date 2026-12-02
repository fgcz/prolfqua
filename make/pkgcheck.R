# The rOpenSci review checks, as the ropensci-review-bot runs them: pkgcheck with srr, pkgstats and goodpractice
# (covr, cyclocomp, lintr, R CMD check). Prints the full report; exits with status 1 when pkgcheck reports a failing
# check. Checks marked as optional (:eyes:) are printed but do not fail. Used by `make pkgcheck`, `make check` and the
# pkgcheck GitHub workflow.
chk <- pkgcheck::pkgcheck(".")
print(chk)

# The report as the bot posts it on the submission issue: the srr counts of `check srr` and the report of
# `check package`. Written to .pkgcheck/pkgcheck.md and .pkgcheck/pkgcheck.html, and to the job summary on GitHub.
srr <- suppressMessages(srr::srr_report(".", view = FALSE, roxygenise = FALSE))
srr_counts <- unlist(lapply(grep("^## Standards with", srr), function(i) {
  section <- srr[i:(grep("^- Total :", srr)[grep("^- Total :", srr) > i][1])]
  c(section[1], "", grep("^- ", section, value = TRUE), "")
}))
# Workaround: checks_to_markdown() returns a list, because its "GitHub Workflow Results" table is one element of
# several lines; unlist() makes it the character vector writeLines() needs (pkgcheck bug behind
# ropensci-review-tools/pkgcheck-action#77).
md <- c(
  "## 'srr' standards compliance",
  "",
  srr_counts,
  unlist(pkgcheck::checks_to_markdown(chk, render = FALSE))
)
dir.create(".pkgcheck", showWarnings = FALSE)
writeLines(md, ".pkgcheck/pkgcheck.md")
invisible(file.copy(pkgcheck::render_md2html(md, open = FALSE), ".pkgcheck/pkgcheck.html", overwrite = TRUE))
job_summary <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(job_summary)) {
  write(md, job_summary, append = TRUE)
}
cat("pkgcheck report:", normalizePath(".pkgcheck/pkgcheck.html"), "\n")

if (!attr(pkgcheck:::summarise_all_checks(chk), "checks_okay")) {
  quit(status = 1L)
}
