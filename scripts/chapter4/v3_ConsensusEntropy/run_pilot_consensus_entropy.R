## Method 3 consensus-entropy pilot runner.
##
## Default mode is a small smoke test. Run the planned pilot with:
##   Rscript scripts/chapter4/v3_ConsensusEntropy/run_pilot_consensus_entropy.R pilot

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else "scripts/chapter4/v3_ConsensusEntropy/run_pilot_consensus_entropy.R"
find_project_root <- function(start) {
  current <- normalizePath(start, mustWork = FALSE)
  repeat {
    if (file.exists(file.path(current, "Grouped T-copula.Rproj"))) return(current)
    parent <- dirname(current)
    if (identical(parent, current)) break
    current <- parent
  }
  normalizePath(getwd())
}
project_root <- find_project_root(dirname(script_path))
setwd(project_root)

source(file.path("scripts", "chapter4", "AR_Codex", "R", "ar_counts.R"))
source(file.path("scripts", "chapter4", "AR_Codex", "R", "ar_transforms.R"))

required_packages <- c("nvmix", "mclust")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

script_dir <- file.path("scripts", "chapter4", "v3_ConsensusEntropy")
results_dir <- file.path(script_dir, "results")
raw_dir <- file.path(results_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

parse_int_csv <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  as.integer(strsplit(value, ",", fixed = TRUE)[[1]])
}

normalize_grouping <- function(S) {
  if (length(S) == 0L || all(is.na(S))) return(as.integer(S))
  as.integer(factor(S, levels = unique(S)))
}

group_string <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  paste(as.integer(x), collapse = " ")
}

numeric_string <- function(x, digits = 8L) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  paste(format(signif(as.numeric(x), digits), scientific = FALSE, trim = TRUE), collapse = " ")
}

matrix_to_long <- function(M, N, rep_id, K, matrix_type, order_by = NULL) {
  if (!is.null(order_by)) {
    M <- M[order_by, order_by, drop = FALSE]
  }
  data.frame(
    N = N,
    rep = rep_id,
    K = K,
    matrix_type = matrix_type,
    row = rep(seq_len(nrow(M)), times = ncol(M)),
    col = rep(seq_len(ncol(M)), each = nrow(M)),
    value = as.vector(M),
    stringsAsFactors = FALSE
  )
}

binary_entropy <- function(F) {
  eps <- .Machine$double.eps
  P <- pmin(pmax(F, eps), 1 - eps)
  H <- -(P * log(P) + (1 - P) * log(1 - P)) / log(2)
  diag(H) <- 0
  H
}

consensus_matrix <- function(label_mat) {
  B <- nrow(label_mat)
  d <- ncol(label_mat)
  F <- matrix(0, d, d)
  for (b in seq_len(B)) {
    F <- F + outer(label_mat[b, ], label_mat[b, ], "==")
  }
  F <- F / B
  diag(F) <- 1
  F
}

consensus_contrast <- function(F, labels) {
  lower <- lower.tri(F)
  within <- outer(labels, labels, "==")
  within_values <- F[lower & within]
  between_values <- F[lower & !within]
  if (!length(within_values) || !length(between_values)) return(0)
  mean(within_values, na.rm = TRUE) - mean(between_values, na.rm = TRUE)
}

c02_v07_v04_distance_once <- function(U, q = 0.5, a = 0.5, epsilon = 1e-8) {
  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  D <- matrix(0, d, d)
  A <- B <- ell <- matrix(NA_real_, d, d)
  region <- matrix(NA_character_, d, d)

  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      reg <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
      cnt <- ar_codex_pair_counts(U[, i], U[, j], q = max(q, 0.6), region = reg)
      e <- ar_codex_safe_log_ratio(cnt["A"], cnt["B"], a = a)
      se <- ar_codex_safe_se(cnt["A"], cnt["B"], a = a)
      val <- max(0, abs(e) - se)

      A[i, j] <- cnt["A"]
      B[i, j] <- cnt["B"]
      A[j, i] <- cnt["B"]
      B[j, i] <- cnt["A"]
      ell[i, j] <- e
      ell[j, i] <- -e
      D[i, j] <- D[j, i] <- val
      region[i, j] <- region[j, i] <- reg
    }
  }

  diag(A) <- diag(B) <- NA_real_
  diag(ell) <- diag(D) <- 0
  list(D = ar_codex_symmetrise_distance(D), A = A, B = B, ell = ell, region = region)
}

bootstrap_structure <- function(U, config, bootstrap_seed) {
  n <- nrow(U)
  d <- ncol(U)
  D_array <- array(NA_real_, c(d, d, config$B))
  labels_by_k <- setNames(
    lapply(config$K_range, function(k) matrix(NA_integer_, config$B, d)),
    as.character(config$K_range)
  )

  set.seed(bootstrap_seed)
  boot_indices <- matrix(sample(seq_len(n), n * config$B, replace = TRUE), nrow = config$B, ncol = n)

  for (b in seq_len(config$B)) {
    one <- c02_v07_v04_distance_once(
      U[boot_indices[b, ], , drop = FALSE],
      q = config$q,
      a = config$a,
      epsilon = config$epsilon
    )
    D_array[, , b] <- one$D
    hc_b <- stats::hclust(stats::as.dist(one$D), method = config$linkage)
    for (k in config$K_range) {
      labels_by_k[[as.character(k)]][b, ] <- normalize_grouping(stats::cutree(hc_b, k = k))
    }
  }

  D_median <- apply(D_array, c(1, 2), stats::median, na.rm = TRUE)
  diag(D_median) <- 0
  D_median <- ar_codex_symmetrise_distance(D_median)
  hc_median <- stats::hclust(stats::as.dist(D_median), method = config$linkage)

  k_rows <- vector("list", length(config$K_range))
  consensus_by_k <- list()
  entropy_by_k <- list()

  for (idx in seq_along(config$K_range)) {
    k <- config$K_range[idx]
    key <- as.character(k)
    F <- consensus_matrix(labels_by_k[[key]])
    H <- binary_entropy(F)
    S_k <- normalize_grouping(stats::cutree(hc_median, k = k))
    contrast <- consensus_contrast(F, S_k)
    mean_entropy <- mean(H[lower.tri(H)], na.rm = TRUE)

    consensus_by_k[[key]] <- F
    entropy_by_k[[key]] <- H
    k_rows[[idx]] <- data.frame(
      K = k,
      MeanEntropy_K = mean_entropy,
      ConsensusContrast_K = contrast,
      StableBlockScore_K = contrast * (1 - mean_entropy),
      ARI_K = mclust::adjustedRandIndex(config$S0, S_k),
      S_K_string = group_string(S_k),
      stringsAsFactors = FALSE
    )
  }

  k_metrics <- do.call(rbind, k_rows)
  k_metrics$StableBlockScore_K[!is.finite(k_metrics$StableBlockScore_K)] <- 0
  max_score <- max(k_metrics$StableBlockScore_K, na.rm = TRUE)
  K_star <- min(k_metrics$K[k_metrics$StableBlockScore_K == max_score])
  S_star <- normalize_grouping(stats::cutree(hc_median, k = K_star))
  oracle_K4 <- normalize_grouping(stats::cutree(hc_median, k = config$K0))

  list(
    D_median = D_median,
    hc_median = hc_median,
    labels_by_k = labels_by_k,
    consensus_by_k = consensus_by_k,
    entropy_by_k = entropy_by_k,
    k_metrics = k_metrics,
    K_star = K_star,
    S_star = S_star,
    oracle_K4 = oracle_K4
  )
}

fit_selected_nu <- function(U, S_star) {
  K_star <- length(unique(S_star))
  t0 <- proc.time()
  out <- tryCatch(
    {
      fit <- nvmix::fitgStudentcopula(
        u = U,
        groupings = S_star,
        scale = NULL,
        df.init = rep(5, K_star),
        fit.method = "joint-MLE",
        verbose = FALSE
      )
      elapsed <- (proc.time() - t0)[["elapsed"]]
      nu_hat <- as.numeric(fit$df)
      if (!length(nu_hat)) nu_hat <- as.numeric(fit$par.ests$df)
      if (!length(nu_hat)) nu_hat <- rep(NA_real_, K_star)
      list(ok = TRUE, elapsed = elapsed, nu_hat = nu_hat, error = NA_character_)
    },
    error = function(e) {
      elapsed <- (proc.time() - t0)[["elapsed"]]
      list(ok = FALSE, elapsed = elapsed, nu_hat = rep(NA_real_, K_star), error = conditionMessage(e))
    }
  )
  out
}

make_config <- function(mode) {
  S0 <- c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L)
  nu0 <- c(2, 5, 8, 15)
  N_values <- if (identical(mode, "pilot")) c(200L, 500L, 1000L) else 80L
  R <- if (identical(mode, "pilot")) 10L else 1L
  B <- if (identical(mode, "pilot")) 200L else 5L
  list(
    mode = mode,
    method = "C02_V07_V04",
    region_definition = AR_CODEX_C02_REGION_DEFINITION,
    N_values = parse_int_csv("CE_N_VALUES", N_values),
    R = as.integer(Sys.getenv("CE_R", unset = as.character(R))),
    B = as.integer(Sys.getenv("CE_B", unset = as.character(B))),
    q = as.numeric(Sys.getenv("CE_Q", unset = "0.5")),
    a = as.numeric(Sys.getenv("CE_A", unset = "0.5")),
    epsilon = as.numeric(Sys.getenv("CE_EPSILON", unset = "1e-8")),
    rho = as.numeric(Sys.getenv("CE_RHO", unset = "0.7")),
    S0 = S0,
    nu0 = nu0,
    nu0_variable = nu0[S0],
    K0 = length(unique(S0)),
    K_range = parse_int_csv("CE_K_RANGE", 1:9),
    linkage = Sys.getenv("CE_LINKAGE", unset = "complete"),
    seed_base = as.integer(Sys.getenv("CE_SEED", unset = "20260628")),
    run_nu_fit = !identical(tolower(Sys.getenv("CE_RUN_NU_FIT", unset = "true")), "false")
  )
}

run_one_replicate <- function(N, rep_id, config) {
  d <- length(config$S0)
  Sigma <- matrix(config$rho, d, d)
  diag(Sigma) <- 1

  data_seed <- config$seed_base + N * 100L + rep_id
  bootstrap_seed <- config$seed_base + N * 1000L + rep_id
  set.seed(data_seed)
  U <- nvmix::rgStudentcopula(N, groupings = config$S0, df = config$nu0, scale = Sigma)

  raw_path <- file.path(raw_dir, sprintf("n%04d_rep%03d.rds", N, rep_id))
  raw_input <- list(
    N = N,
    rep = rep_id,
    U = U,
    S0 = config$S0,
    nu0 = config$nu0,
    Sigma = Sigma,
    data_seed = data_seed,
    bootstrap_seed = bootstrap_seed
  )

  total_t0 <- proc.time()
  structure_t0 <- proc.time()
  structure <- bootstrap_structure(U, config, bootstrap_seed)
  structure_runtime_sec <- (proc.time() - structure_t0)[["elapsed"]]

  if (isTRUE(config$run_nu_fit)) {
    nu_fit <- fit_selected_nu(U, structure$S_star)
  } else {
    nu_fit <- list(ok = NA, elapsed = NA_real_, nu_hat = rep(NA_real_, structure$K_star), error = "nu fit skipped")
  }
  total_runtime_sec <- (proc.time() - total_t0)[["elapsed"]]

  nu_variable_hat <- nu_fit$nu_hat[structure$S_star]
  nu_diff <- nu_variable_hat - config$nu0_variable

  saveRDS(c(raw_input, list(
    D_median = structure$D_median,
    labels_by_k = structure$labels_by_k,
    consensus_by_k = structure$consensus_by_k,
    entropy_by_k = structure$entropy_by_k,
    K_star = structure$K_star,
    S_star = structure$S_star,
    oracle_K4 = structure$oracle_K4,
    nu_fit = nu_fit
  )), raw_path)

  rep_summary <- data.frame(
    N = N,
    rep = rep_id,
    method = config$method,
    region_definition = config$region_definition,
    linkage = config$linkage,
    B = config$B,
    K_star = structure$K_star,
    oracle_ARI_K4 = mclust::adjustedRandIndex(config$S0, structure$oracle_K4),
    mean_ARI_over_K = mean(structure$k_metrics$ARI_K, na.rm = TRUE),
    selected_K_ARI = mclust::adjustedRandIndex(config$S0, structure$S_star),
    K_error = structure$K_star - config$K0,
    abs_K_error = abs(structure$K_star - config$K0),
    S_star_string = group_string(structure$S_star),
    nu_hat_string = numeric_string(nu_fit$nu_hat),
    nu_variable_hat_string = numeric_string(nu_variable_hat),
    nu_MAE = mean(abs(nu_diff), na.rm = TRUE),
    nu_RMSE = sqrt(mean(nu_diff^2, na.rm = TRUE)),
    nu_fit_ok = isTRUE(nu_fit$ok),
    nu_fit_error = nu_fit$error,
    structure_runtime_sec = structure_runtime_sec,
    nu_fit_runtime_sec = nu_fit$elapsed,
    total_runtime_sec = total_runtime_sec,
    raw_path = raw_path,
    stringsAsFactors = FALSE
  )

  k_metrics <- cbind(
    data.frame(N = N, rep = rep_id, method = config$method, linkage = config$linkage, B = config$B),
    structure$k_metrics
  )

  selected_key <- as.character(structure$K_star)
  oracle_key <- as.character(config$K0)
  order_star <- order(structure$S_star, seq_along(structure$S_star))
  order_truth <- order(config$S0, seq_along(config$S0))
  consensus_long <- rbind(
    matrix_to_long(structure$consensus_by_k[[selected_key]], N, rep_id, structure$K_star, "selected_K_ordered_by_S_star", order_star),
    matrix_to_long(structure$consensus_by_k[[oracle_key]], N, rep_id, config$K0, "oracle_K0_ordered_by_S0", order_truth)
  )
  entropy_long <- rbind(
    matrix_to_long(structure$entropy_by_k[[selected_key]], N, rep_id, structure$K_star, "selected_K_ordered_by_S_star", order_star),
    matrix_to_long(structure$entropy_by_k[[oracle_key]], N, rep_id, config$K0, "oracle_K0_ordered_by_S0", order_truth)
  )

  list(
    replicate_summary = rep_summary,
    k_metrics = k_metrics,
    consensus_heatmap_long = consensus_long,
    entropy_heatmap_long = entropy_long,
    raw_manifest = data.frame(
      N = N,
      rep = rep_id,
      raw_path = raw_path,
      data_seed = data_seed,
      bootstrap_seed = bootstrap_seed,
      stringsAsFactors = FALSE
    )
  )
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) tolower(args[[1]]) else Sys.getenv("CE_MODE", unset = "smoke")
if (!mode %in% c("smoke", "pilot")) {
  stop("Mode must be 'smoke' or 'pilot'.", call. = FALSE)
}
config <- make_config(mode)

cat("Consensus-entropy pilot runner\n")
cat("mode:", config$mode, "\n")
cat("N:", paste(config$N_values, collapse = ", "), " R:", config$R, " B:", config$B, "\n")

results <- list()
counter <- 0L
for (N in config$N_values) {
  for (rep_id in seq_len(config$R)) {
    counter <- counter + 1L
    cat(sprintf("[%d/%d] N=%d rep=%d\n", counter, length(config$N_values) * config$R, N, rep_id))
    results[[counter]] <- run_one_replicate(N, rep_id, config)
  }
}

replicate_summary <- do.call(rbind, lapply(results, `[[`, "replicate_summary"))
k_metrics <- do.call(rbind, lapply(results, `[[`, "k_metrics"))
consensus_heatmap_long <- do.call(rbind, lapply(results, `[[`, "consensus_heatmap_long"))
entropy_heatmap_long <- do.call(rbind, lapply(results, `[[`, "entropy_heatmap_long"))
raw_manifest <- do.call(rbind, lapply(results, `[[`, "raw_manifest"))

main <- list(
  config = config,
  replicate_summary = replicate_summary,
  k_metrics = k_metrics,
  consensus_heatmap_long = consensus_heatmap_long,
  entropy_heatmap_long = entropy_heatmap_long,
  raw_manifest = raw_manifest
)

saveRDS(main, file.path(results_dir, "pilot_consensus_entropy.rds"))
utils::write.csv(replicate_summary, file.path(results_dir, "replicate_summary.csv"), row.names = FALSE)
utils::write.csv(k_metrics, file.path(results_dir, "k_metrics.csv"), row.names = FALSE)
utils::write.csv(consensus_heatmap_long, file.path(results_dir, "consensus_heatmap_long.csv"), row.names = FALSE)
utils::write.csv(entropy_heatmap_long, file.path(results_dir, "entropy_heatmap_long.csv"), row.names = FALSE)
utils::write.csv(raw_manifest, file.path(results_dir, "raw_manifest.csv"), row.names = FALSE)

cat("Wrote results to ", file.path(results_dir, "pilot_consensus_entropy.rds"), "\n", sep = "")
