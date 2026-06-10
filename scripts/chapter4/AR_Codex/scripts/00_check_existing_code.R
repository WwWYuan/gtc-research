# Inspect existing code and write logs/codebase_inventory.txt.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()

status <- ar_codex_git_status_text()
inventory_path <- file.path(AR_CODEX_PATHS$logs, "codebase_inventory.txt")

files <- c(
  "Script/chapter4/AR method pipline script.R",
  "Script/chapter4/Bootstrap_AR_median.R",
  "Script/chapter4/Bootstrap_AR_consensus.R",
  "Script/Functions/Cluster_Evaluation_Metrics.R",
  "Script/Functions/AIC_BIC_LRtest_gtCopula.R",
  "Script/chapter4/Bootstrap_2.Rmd",
  "Script/chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.R"
)

file_summary <- vapply(files, function(path) {
  if (!file.exists(path)) return("missing")
  sprintf("exists; %s bytes; %s lines", file.info(path)$size, length(readLines(path, warn = FALSE)))
}, character(1))

lines <- c(
  "AR_Codex codebase inventory",
  sprintf("Generated: %s", ar_codex_timestamp()),
  "",
  "Git status before setup-stage execution:",
  status,
  "",
  "Relevant files:",
  sprintf("- %s: %s", names(file_summary), unname(file_summary)),
  "",
  "Current Method 3 benchmark implementation:",
  "- `Script/chapter4/AR method pipline script.R` defines the reusable Method 3 primitives: `sim_grouped_t_copula()`, `compute_AR_pair()`, `compute_AR_matrix()`, `compute_D()`, `D_formulas`, `compute_D_star()`, `select_K_star()`, `grouped_t_AR_pipeline()`, and consensus helpers.",
  "- The benchmark distance used by the median-bootstrap Method 3 script is `D1 = (abs(log(ar_ij)) + abs(log(ar_ji))) / 2` with `q = 0.5`, median aggregation over bootstrap distance matrices, and hierarchical clustering.",
  "- `Script/chapter4/Bootstrap_AR_median.R` is the closest single-run Method 3 benchmark script. It is not safe to source directly because it runs a full experiment at the bottom. AR_Codex therefore wraps the same functions and logic from the safe pipeline file.",
  "- `Script/chapter4/Bootstrap_AR_consensus.R` implements an Algorithm 3 consensus-matrix variant and documents a consensus alternative, but it is not used as the main benchmark wrapper.",
  "",
  "Simulation generation and true labels:",
  "- `sim_grouped_t_copula(n, dof_vec, Sigma)` calls `nvmix::rgStudentcopula()` with group labels derived from unique degrees of freedom. The AR_Codex benchmark uses the same function.",
  "- The existing Method 3 example uses `dof_true = c(2,2,5,5,8,8,15,15,15)`, equicorrelation `Sigma` with off-diagonal 0.70, and true labels from equal degrees of freedom.",
  "",
  "Evaluation metrics:",
  "- `Script/Functions/Cluster_Evaluation_Metrics.R` provides `WCSS_BallHall()`, `AIC_BIC()`, and `find_knee()`.",
  "- Method 3 scripts use `mclust::adjustedRandIndex()` for ARI against true labels.",
  "- AR_Codex records ARI, oracle-K ARI, selected K, runtime, failure flags, NaN counts, zero-count diagnostics where available, and within/between true-group distance summaries.",
  "",
  "K-selection:",
  "- The Method 3 median script evaluates K over `K_range` with `WCSS_BallHall(D_star[lower.tri(D_star)], k, hc_star)` and `find_knee()`.",
  "- It also attempts min-AIC via `fitgStudentcopula()` through `AIC_BIC()`. Because that is expensive and can fail in small runs, AR_Codex keeps Knee-WCSS as the shared main selector and stores AIC only when `AR_CODEX_RUN_AIC` is enabled.",
  "",
  "Method 1/2 availability:",
  "- `Script/chapter4/Bootstrap_2.Rmd` contains Method 2 CCC and cluster-on-distribution comparisons, including `results_df_CCC`, `results_df_CD`, min-AIC selection, ARI, and co-clustering heatmaps. It is exploratory Rmd code, not a clean reusable runner.",
  "- `Script/chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.R` compares CCC vs CD over 20 samples and has Method 2 evidence, but it is not a parameterized AR_Codex runner.",
  "- A directly reusable Method 1 runner was not found in the first inspection pass. Final comparison will document Method 1/2 as available from existing exploratory outputs only unless a clean runner is added later.",
  "",
  "Ambiguous assumptions:",
  "- The lowercase `scripts/chapter4/AR_Codex/` path is treated as authoritative for all new artifacts.",
  "- The main benchmark is the median-bootstrap Method 3 path, not the consensus variant.",
  "- Main comparisons use the Knee-WCSS selected K for all methods; oracle-K ARI is recorded to separate distance quality from K-selection noise.",
  "- Ward linkage is documented but the benchmark example uses complete linkage. AR_Codex follows the benchmark example with complete linkage."
)

cat(paste(lines, collapse = "\n"), file = inventory_path)
ar_codex_log_message(sprintf("00_check_existing_code.R wrote %s", inventory_path))
ar_codex_append_task_note(
  "Setup Inventory",
  c(
    "- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.",
    "- What was tested? Script completed from project root.",
    "- What passed? Inventory file generated under AR_Codex logs.",
    "- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.",
    "- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target."
  )
)
