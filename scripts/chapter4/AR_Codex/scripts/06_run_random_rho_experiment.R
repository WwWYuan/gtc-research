# Run the V2 random-rho unit-ball experiment.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
ar_codex_require_packages(c("nvmix", "ggplot2", "mclust"))
ar_codex_source_project_functions()
source(file.path(AR_CODEX_PATHS$root, "R", "ar_counts.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_transforms.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_distances.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_clustering.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_evaluation.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_variants.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_combined_method.R"))

ar_codex_spd_correlation <- function(M, min_eigen = 1e-6) {
  M <- (M + t(M)) / 2
  eg <- eigen(M, symmetric = TRUE)
  vals <- pmax(eg$values, min_eigen)
  repaired <- eg$vectors %*% diag(vals, nrow = length(vals)) %*% t(eg$vectors)
  repaired <- (repaired + t(repaired)) / 2
  stats::cov2cor(repaired)
}

ar_codex_random_unit_ball_sigma <- function(d, latent_dim = d, seed = NULL, min_eigen = 1e-6) {
  if (!is.null(seed)) set.seed(seed)
  Z <- matrix(stats::rnorm(d * latent_dim), nrow = d, ncol = latent_dim)
  norms <- sqrt(rowSums(Z^2))
  Z <- Z / pmax(norms, .Machine$double.eps)
  radii <- stats::runif(d)^(1 / latent_dim)
  X <- Z * radii
  gram <- X %*% t(X)
  jitter <- min_eigen
  Sigma <- ar_codex_spd_correlation(gram + diag(jitter, d), min_eigen = min_eigen)
  eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  while (min(eig) <= min_eigen) {
    jitter <- jitter * 10
    Sigma <- ar_codex_spd_correlation(gram + diag(jitter, d), min_eigen = min_eigen)
    eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  }
  list(
    Sigma = Sigma,
    diagnostics = data.frame(
      symmetric = isTRUE(all.equal(Sigma, t(Sigma), tolerance = 1e-8)),
      unit_diagonal = isTRUE(all.equal(diag(Sigma), rep(1, d), tolerance = 1e-8)),
      min_eigen = min(eig),
      jitter = jitter,
      positive_definite = min(eig) > 0,
      stringsAsFactors = FALSE
    )
  )
}

ar_codex_run_random_method <- function(method, U, true_labels, settings) {
  if (identical(method, "C02_V05_V07")) {
    return(ar_codex_run_c02_on_U(
      U = U,
      true_labels = true_labels,
      settings = settings,
      q_grid = AR_CODEX_Q_GRID,
      a = AR_CODEX_PSEUDOCOUNT,
      epsilon = AR_CODEX_EPSILON,
      run_bic = AR_CODEX_RUN_BIC
    ))
  }

  ar_codex_run_variant_on_U(
    variant_id = method,
    U = U,
    true_labels = true_labels,
    settings = settings,
    q_grid = AR_CODEX_Q_GRID,
    a = AR_CODEX_PSEUDOCOUNT,
    epsilon = AR_CODEX_EPSILON,
    run_bic = AR_CODEX_RUN_BIC,
    v09b_threshold = AR_CODEX_V09B_EPSILON
  )
}

status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  "V2 Random-Rho Stage Start",
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Branch target: `ar-codex/v2-random-rho`.",
    sprintf("- Plan: run random-rho methods `%s`.", paste(AR_CODEX_RANDOM_RHO_METHODS, collapse = ", "))
  )
)

rows <- list()
raw <- list()
dist_parts <- list()
sigma_diag <- list()
counter <- 0L

for (rep_id in seq_len(AR_CODEX_RANDOM_RHO_SETTINGS$reps)) {
  sigma_obj <- ar_codex_random_unit_ball_sigma(
    d = AR_CODEX_DIM,
    latent_dim = AR_CODEX_DIM,
    seed = AR_CODEX_SEED + 10000L + rep_id
  )
  Sigma <- sigma_obj$Sigma
  sigma_diag[[rep_id]] <- data.frame(rep = rep_id, sigma_obj$diagnostics)
  set.seed(AR_CODEX_SEED + 20000L + rep_id)
  U <- sim_grouped_t_copula(AR_CODEX_RANDOM_RHO_SETTINGS$n, AR_CODEX_DOF_TRUE, Sigma)

  for (method in AR_CODEX_RANDOM_RHO_METHODS) {
    counter <- counter + 1L
    res <- tryCatch(
      ar_codex_run_random_method(method, U, AR_CODEX_TRUE_LABELS, AR_CODEX_RANDOM_RHO_SETTINGS),
      error = function(e) {
        out <- ar_codex_failure_result(method, AR_CODEX_DIM, conditionMessage(e))
        out$S_true <- AR_CODEX_TRUE_LABELS
        out
      }
    )
    rows[[counter]] <- ar_codex_result_row(rep_id, res, AR_CODEX_RANDOM_RHO_SETTINGS)
    raw[[counter]] <- c(res, list(Sigma = Sigma, Sigma_diagnostics = sigma_diag[[rep_id]]))
    if (nrow(res$distance_long)) {
      dist_parts[[counter]] <- data.frame(rep = rep_id, method = res$method, res$distance_long)
    } else {
      dist_parts[[counter]] <- data.frame(rep = integer(), method = character(), pair_type = character(), distance = numeric())
    }
  }
}

result_rows <- do.call(rbind, rows)
summary_rows <- ar_codex_summarise_results(result_rows)
dist_long <- do.call(rbind, dist_parts)
sigma_diag_rows <- do.call(rbind, sigma_diag)
plot_data <- ar_codex_plot_method_suite(result_rows, raw, dist_long, AR_CODEX_PATHS$plots_random_rho, "random_rho")

ar_codex_write_csv(result_rows, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_replicates.csv"))
ar_codex_write_csv(summary_rows, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_summary.csv"))
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_distance_separation.csv"))
ar_codex_write_csv(sigma_diag_rows, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_sigma_diagnostics.csv"))
ar_codex_write_csv(plot_data$mean_distance_long, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_mean_distances_long.csv"))
ar_codex_write_csv(plot_data$coclustering_long, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_coclustering_long.csv"))
ar_codex_save_rds(raw, file.path(AR_CODEX_PATHS$results_random_rho, "random_rho_raw.rds"))

report <- c(
  "# AR_Codex V2 Random-Rho Unit-Ball Report",
  "",
  sprintf("Generated: %s", ar_codex_timestamp()),
  "",
  sprintf("- Run mode: `%s`", AR_CODEX_RANDOM_RHO_SETTINGS$run_mode),
  sprintf("- Methods: `%s`", paste(AR_CODEX_RANDOM_RHO_METHODS, collapse = ", ")),
  sprintf("- Sample size per replicate: `%s`", AR_CODEX_RANDOM_RHO_SETTINGS$n),
  sprintf("- Replicates: `%s`", AR_CODEX_RANDOM_RHO_SETTINGS$reps),
  sprintf("- Bootstrap distance replicates: `%s`", AR_CODEX_RANDOM_RHO_SETTINGS$B),
  sprintf("- BIC timeout per fit: `%s` seconds", AR_CODEX_BIC_TIMEOUT_SEC),
  sprintf("- Rows with unavailable BIC-selected K: `%s` of `%s`", sum(is.na(result_rows$K_bic)), nrow(result_rows)),
  "",
  "## Sigma Diagnostics",
  "",
  paste(utils::capture.output(print(sigma_diag_rows, row.names = FALSE)), collapse = "\n"),
  "",
  "## Summary",
  "",
  paste(utils::capture.output(print(summary_rows, row.names = FALSE)), collapse = "\n")
)
cat(paste(report, collapse = "\n"), file = file.path(AR_CODEX_PATHS$results_random_rho, "AR_Codex_V2_random_rho_report.md"))

ar_codex_log_message("06_run_random_rho_experiment.R completed V2 random-rho experiment.")
ar_codex_append_task_note(
  "V2 Random-Rho Complete",
  c(
    sprintf("- What changed? Ran random-rho unit-ball experiment in `%s` mode.", AR_CODEX_RANDOM_RHO_SETTINGS$run_mode),
    sprintf("- What was tested? Methods `%s`.", paste(AR_CODEX_RANDOM_RHO_METHODS, collapse = ", ")),
    sprintf("- What passed? Saved outputs under `%s` and plots under `%s`.", AR_CODEX_PATHS$results_random_rho, AR_CODEX_PATHS$plots_random_rho),
    sprintf("- What failed? Failure rows: %s.", sum(result_rows$failure, na.rm = TRUE)),
    "- What assumptions were made? Unit-ball Gram matrices are eigen-repaired to positive-definite correlation matrices before simulation."
  )
)
