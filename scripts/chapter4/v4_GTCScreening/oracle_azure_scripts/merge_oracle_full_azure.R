#!/usr/bin/env Rscript
# Merge independently checkpointed O1 and O2-KL stages. Partial stages are retained and labelled.
root <- normalizePath(getwd(), mustWork = FALSE)
while (!file.exists(file.path(root, "THESIS_STATE.md")) && dirname(root) != root) root <- dirname(root)
if (!file.exists(file.path(root, "THESIS_STATE.md"))) stop("Cannot locate project root containing THESIS_STATE.md", call. = FALSE)
setwd(root)

base <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
o1 <- file.path(base, "oracle_o1_parallel", "o1", "final")
o2 <- file.path(base, "oracle_o2kl_azure", "full")
out <- file.path(base, "oracle_full_azure", "final")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

atom <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".csv")
  utils::write.csv(x, tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}
read_if_valid <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
}
bind_available <- function(paths, target) {
  rows <- Filter(Negate(is.null), lapply(paths, read_if_valid))
  if (!length(rows)) return(FALSE)
  atom(do.call(rbind, rows), file.path(out, target))
  TRUE
}

merged <- c(
  ceilings = bind_available(c(file.path(o1, "oracle_ceilings.csv"), file.path(o2, "oracle_o2kl_ceilings.csv")), "oracle_ceilings.csv"),
  raw_scores = bind_available(c(file.path(o1, "oracle_raw_scores.csv"), file.path(o2, "oracle_raw_scores.csv")), "oracle_raw_scores.csv"),
  parameters = bind_available(c(file.path(o1, "oracle_pseudotrue_parameters.csv"), file.path(o2, "oracle_o2kl_parameters.csv")), "oracle_pseudotrue_parameters.csv"),
  qc = bind_available(c(file.path(o1, "oracle_numerical_qc.csv"), file.path(o2, "oracle_o2kl_qc.csv")), "oracle_numerical_qc.csv"),
  scales = bind_available(c(file.path(o1, "oracle_pseudotrue_scale_details.csv"), file.path(o2, "oracle_o2kl_scale.csv")), "oracle_pseudotrue_scale_details.csv"),
  states = bind_available(c(file.path(o1, "oracle_run_states.csv"), file.path(o2, "oracle_run_states.csv")), "oracle_run_states.csv"),
  stage_status = bind_available(c(file.path(o1, "oracle_stage_status.csv"), file.path(o2, "oracle_stage_status.csv")), "oracle_stage_status.csv")
)

details <- file.path(o1, "oracle_numerical_qc_details.csv")
if (file.exists(details) && !file.copy(details, file.path(out, "oracle_numerical_qc_details.csv"), overwrite = TRUE)) {
  warning("Could not copy O1 numerical QC details")
}

stage_status <- read_if_valid(file.path(out, "oracle_stage_status.csv"))
scientifically_complete <- !is.null(stage_status) && nrow(stage_status) >= 2L && all(as.logical(stage_status$complete))
atom(data.frame(scientifically_complete = scientifically_complete,
  merged_components = paste(names(merged)[merged], collapse = ","),
  missing_components = paste(names(merged)[!merged], collapse = ","),
  note = if (scientifically_complete) "All declared stages complete" else "Partial output: inspect state and QC tables; do not treat as a complete grid"),
  file.path(out, "oracle_merge_status.csv"))

report_inputs <- c("oracle_ceilings.csv", "oracle_pseudotrue_parameters.csv", "oracle_numerical_qc.csv")
report_ready <- all(file.exists(file.path(out, report_inputs)))
report_ok <- FALSE
if (report_ready) {
  Sys.setenv(ORACLE_RESULTS_DIR = normalizePath(out))
  report_ok <- tryCatch({
    rmarkdown::render("scripts/chapter4/v4_GTCScreening/report/oracle_ceiling_report.Rmd",
      output_dir = file.path(dirname(out), "report"), quiet = TRUE)
    TRUE
  }, error = function(e) {
    message("Report rendering failed after durable merge: ", conditionMessage(e))
    FALSE
  })
}
atom(data.frame(report_ready = report_ready, report_rendered = report_ok), file.path(out, "oracle_report_status.csv"))
cat("Merged labelled partial/complete oracle outputs: ", out, "; report_rendered=", report_ok, "\n", sep = "")
