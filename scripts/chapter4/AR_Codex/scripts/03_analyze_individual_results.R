# Analyze individual V01-V10 results and record evidence for combined-method design.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
source(file.path(AR_CODEX_PATHS$root, "R", "utils.R"))

benchmark_path <- file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_summary.csv")
individual_path <- file.path(AR_CODEX_PATHS$results_individual, "individual_variant_summary.csv")
if (!file.exists(benchmark_path)) stop("Missing benchmark summary: ", benchmark_path, call. = FALSE)
if (!file.exists(individual_path)) stop("Missing individual summary: ", individual_path, call. = FALSE)

benchmark <- utils::read.csv(benchmark_path, check.names = FALSE)
individual <- utils::read.csv(individual_path, check.names = FALSE)
bench_ari <- benchmark$ARI_knee_mean[match(AR_CODEX_BENCHMARK_METHOD, benchmark$method)]
bench_sep <- benchmark$separation_mean[match("M3_benchmark", benchmark$method)]
if (is.na(bench_sep)) bench_sep <- benchmark$separation_mean[match(AR_CODEX_BENCHMARK_METHOD, benchmark$method)]

analysis <- individual
analysis$delta_ARI_vs_benchmark <- analysis$ARI_knee_mean - bench_ari
analysis$delta_separation_vs_benchmark <- analysis$separation_mean - bench_sep
analysis$evidence_score <- analysis$delta_ARI_vs_benchmark +
  0.25 * analysis$delta_separation_vs_benchmark -
  0.05 * analysis$failure_rate
analysis <- analysis[order(-analysis$evidence_score, -analysis$ARI_knee_mean), ]
analysis$supported_component <- analysis$delta_ARI_vs_benchmark >= 0 |
  analysis$oracle_ARI_mean >= bench_ari |
  analysis$delta_separation_vs_benchmark > 0

ar_codex_write_csv(analysis, file.path(AR_CODEX_PATHS$results_individual, "individual_evidence_analysis.csv"))

top <- head(analysis, 4)
evidence_lines <- c(
  "# Individual Variant Evidence",
  "",
  sprintf("Benchmark ARI mean: %.4f", bench_ari),
  sprintf("Benchmark distance separation mean: %.4f", bench_sep),
  "",
  "Top ranked variants by evidence score:",
  paste(sprintf("- %s: ARI_knee mean %.4f, ARI_bic mean %.4f, oracle ARI %.4f, separation %.4f, delta ARI %.4f",
                top$method, top$ARI_knee_mean, top$ARI_bic_mean, top$oracle_ARI_mean, top$separation_mean,
                top$delta_ARI_vs_benchmark), collapse = "\n"),
  "",
  "Supported components for combined-method consideration:",
  paste(sprintf("- %s: %s", analysis$method, ifelse(analysis$supported_component, "supported", "not supported")), collapse = "\n"),
  "",
  "Design note: the combined method must use only components with support in this table."
)
analysis_md <- file.path(AR_CODEX_PATHS$results_individual, "individual_evidence_analysis.md")
cat(paste(evidence_lines, collapse = "\n"), file = analysis_md)

ar_codex_log_message("03_analyze_individual_results.R completed individual evidence analysis.")
ar_codex_append_task_note(
  "Individual Evidence Analysis",
  c(
    sprintf("- What changed? Ranked V2 active variants against benchmark `%s` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.", AR_CODEX_BENCHMARK_METHOD),
    "- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.",
    sprintf("- What passed? Evidence outputs saved to `%s`.", AR_CODEX_PATHS$results_individual),
    sprintf("- What failed? No analysis failure; top evidence variant is `%s`.", analysis$method[1]),
    "- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation."
  )
)
