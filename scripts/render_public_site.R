#!/usr/bin/env Rscript
# Render slim GitHub Pages site (methods, results, figures only).
root <- if (requireNamespace("here", quietly = TRUE)) {
  here::here()
} else {
  normalizePath(".", winslash = "/")
}
setwd(root)

if (!file.exists("CTR_Submission_Results_Protocol2101175.Rmd")) {
  stop("Run from repository root (CTR_Submission_Results_Protocol2101175.Rmd not found).")
}

env <- new.env(parent = globalenv())
rmarkdown::render(
  "CTR_Submission_Results_Protocol2101175.Rmd",
  output_file = "index.html",
  params = list(public_site = TRUE),
  envir = env,
  quiet = FALSE
)
message("Wrote index.html (public_site = TRUE).")

# Results summary on the code page, taken from the same run so the two pages cannot disagree.
results_html <- with(env, {
  km_text <- function(d, event, med) {
    ci_high <- if (is.na(med$ucl)) "not estimable" else fmt_num(med$ucl)
    paste0(
      sum(d[[event]]), " events in ", nrow(d), " patients; median ", fmt_num(med$median), " months (95% CI, ",
      fmt_num(med$lcl), " to ", ci_high, ")"
    )
  }
  rows <- c(
    "Patients analyzed" = paste0(evaluable_efficacy_n, " (Cohort 1 low dose)"),
    "Primary endpoint: mean maximum CRP decline, rises counted as 0%" = paste0(fmt_num(primary_mean), "% (SD ", fmt_num(primary_sd), "%)"),
    "One-sided one-sample t-test versus 0" = paste0("t = ", fmt_num(primary_t, 2), ", p = ", fmt_p(primary_p)),
    "Protocol threshold (\u03b1 = 0.025)" = if (primary_p < 0.025) "Met" else "Not met; primary endpoint not met",
    "Post hoc threshold (\u03b1 = 0.05)" = if (primary_p < 0.05) "Met" else "Not met",
    "Post hoc: mean change in CRP, increases counted as positive values" = paste0(
      fmt_change(sens$signed$mean), "% (95% CI, ", fmt_change(sens$signed$ci_high), " to ",
      fmt_change(sens$signed$ci_low), "; p = ", fmt_p(sens$signed$p_t), ")"
    ),
    "Post hoc: patients whose CRP fell or rose" = paste0(n_fell, " fell, ", n_rose, " rose (sign test, p = ", fmt_num(p_sign, 2), ")"),
    "Exploratory: progression-free survival, original schedule" = km_text(surv_pfs, "pfs_event", pfs_med),
    "Exploratory: overall survival, original schedule" = km_text(surv_os, "os_event", os_med)
  )
  paste0(
    "<h2>Main results</h2>\n<table>\n<tr><th>Analysis</th><th>Result</th></tr>\n",
    paste0("<tr><td>", names(rows), "</td><td>", rows, "</td></tr>", collapse = "\n"), "\n</table>"
  )
})
code_page <- paste(readLines("statistical-analysis.html", encoding = "UTF-8"), collapse = "\n")
parts <- regmatches(code_page, regexec("(?s)^(.*<!-- results:start[^>]*-->\n).*?(<!-- results:end -->.*)$", code_page, perl = TRUE))[[1]]
if (length(parts) != 3) stop("Results markers missing in statistical-analysis.html.")
writeLines(paste0(parts[2], results_html, "\n", parts[3]), "statistical-analysis.html", useBytes = TRUE)
message("Wrote results summary to statistical-analysis.html.")
