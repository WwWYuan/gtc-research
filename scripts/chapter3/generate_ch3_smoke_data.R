required_pkgs <- c("nvmix", "copula", "mvtnorm", "mclust", "Matrix")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

find_project_root <- function(start = getwd()) {
  path <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(path, "Grouped T-copula.Rproj")) ||
        file.exists(file.path(path, "scripts", "chapter3", "Design_PilotRun.md"))) {
      return(path)
    }
    parent <- dirname(path)
    if (identical(parent, path)) {
      stop("Could not locate project root from ", start, call. = FALSE)
    }
    path <- parent
  }
}

project_root <- find_project_root()

source(file.path(project_root, "scripts", "chapter4", "AR_Codex", "R", "ar_counts.R"))
source(file.path(project_root, "scripts", "chapter4", "AR_Codex", "R", "ar_transforms.R"))
source(file.path(project_root, "scripts", "chapter4", "AR_Codex", "R", "ar_distances.R"))

clip_u <- function(U, eps = 1e-8) {
  pmin(pmax(U, eps), 1 - eps)
}

env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(default)
  }
  as.integer(value)
}

env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(default)
  }
  as.numeric(value)
}

env_num_vec <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(default)
  }
  as.numeric(trimws(strsplit(value, ",", fixed = TRUE)[[1]]))
}

env_chr <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(default)
  }
  value
}

log_progress <- function(..., start_time = NULL) {
  elapsed <- if (is.null(start_time)) {
    ""
  } else {
    sprintf(" | elapsed %.1f min", as.numeric(difftime(Sys.time(), start_time, units = "mins")))
  }
  message(sprintf("[%s] %s%s", format(Sys.time(), "%H:%M:%S"), paste0(...), elapsed))
}

elapsed_seconds <- function(start) {
  max(0, as.numeric(proc.time()[["elapsed"]] - start))
}

make_scale <- function(d, pattern, rho = 0.7, ar1_rho = 0.75,
                       alpha = 0.5,
                       sign_vec = c(1, -1, -1, 1, -1, 1, -1, -1, 1)) {
  if (pattern == "equicorrelation") {
    P <- matrix(rho, d, d)
    diag(P) <- 1
    return(P)
  }

  if (pattern == "AR1") {
    idx <- seq_len(d)
    return(ar1_rho ^ abs(outer(idx, idx, "-")))
  }

  if (pattern == "signed") {
    s <- sign_vec[seq_len(d)]
    P <- (1 - alpha) * diag(d) + alpha * tcrossprod(s)
    diag(P) <- 1
    return(P)
  }

  stop("Unknown scale pattern: ", pattern, call. = FALSE)
}

format_scale_label <- function(x) {
  sub("equicorrelation_rho_", "equi_", x, fixed = TRUE)
}

gaussian_fit_scale <- function(U) {
  Z <- stats::qnorm(clip_u(U))
  as.matrix(Matrix::nearPD(stats::cor(Z), corr = TRUE)$mat)
}

normal_copula_sample <- function(n, P) {
  cop <- copula::normalCopula(P[lower.tri(P)], dim = ncol(P), dispstr = "un")
  copula::rCopula(n, cop)
}

t_copula_sample <- function(n, P, df) {
  cop <- copula::tCopula(P[lower.tri(P)], dim = ncol(P), dispstr = "un",
                         df = df, df.fixed = TRUE)
  copula::rCopula(n, cop)
}

simulate_scenario <- function(spec, n) {
  if (spec$dgp == "Gaussian") {
    return(normal_copula_sample(n, spec$scale_matrix))
  }
  if (spec$dgp == "t") {
    return(t_copula_sample(n, spec$scale_matrix, spec$nu))
  }
  nvmix::rgStudentcopula(n, groupings = spec$true_group, df = spec$nu,
                         scale = spec$scale_matrix)
}

normal_copula_loglik <- function(U) {
  Z <- stats::qnorm(clip_u(U))
  R <- as.matrix(Matrix::nearPD(stats::cor(Z), corr = TRUE)$mat)
  sum(mvtnorm::dmvnorm(Z, sigma = R, log = TRUE)) -
    sum(stats::dnorm(Z, log = TRUE))
}

info_criteria <- function(loglik, n, npar) {
  c(AIC = 2 * npar - 2 * loglik, BIC = log(n) * npar - 2 * loglik)
}

fit_model_set <- function(U, candidate_group) {
  n <- nrow(U)
  d <- ncol(U)
  corr_par <- d * (d - 1) / 2

  out <- list()
  ll_g <- normal_copula_loglik(U)
  out$Gaussian <- c(model = "Gaussian", loglik = ll_g,
                    npar = corr_par, info_criteria(ll_g, n, corr_par),
                    converged = 1)

  fit_t <- tryCatch(
    nvmix::fitgStudentcopula(u = U, groupings = rep(1, d), scale = NULL,
                             df.init = 5, verbose = FALSE),
    error = function(e) e
  )
  if (inherits(fit_t, "error")) {
    out$t <- c(model = "t", loglik = NA, npar = corr_par + 1,
               AIC = NA, BIC = NA, converged = 0)
  } else {
    ic <- info_criteria(fit_t$max.ll, n, corr_par + 1)
    out$t <- c(model = "t", loglik = fit_t$max.ll, npar = corr_par + 1,
               ic, converged = as.numeric(isTRUE(fit_t$opt.conv == 0)))
    out$t_fit <- fit_t
  }

  k_gtc <- length(unique(candidate_group))
  fit_gtc <- tryCatch(
    nvmix::fitgStudentcopula(u = U, groupings = candidate_group, scale = NULL,
                             df.init = rep(5, k_gtc), verbose = FALSE),
    error = function(e) e
  )
  if (inherits(fit_gtc, "error")) {
    out$GTC <- c(model = "GTC", loglik = NA, npar = corr_par + k_gtc,
                 AIC = NA, BIC = NA, converged = 0)
  } else {
    ic <- info_criteria(fit_gtc$max.ll, n, corr_par + k_gtc)
    out$GTC <- c(model = "GTC", loglik = fit_gtc$max.ll, npar = corr_par + k_gtc,
                 ic, converged = as.numeric(isTRUE(fit_gtc$opt.conv == 0)))
    out$gtc_fit <- fit_gtc
  }
  out
}

risk_from_u <- function(U, probs = c(0.95, 0.99)) {
  X <- stats::qnorm(clip_u(U))
  loss <- -rowMeans(X)
  do.call(rbind, lapply(probs, function(p) {
    var <- as.numeric(stats::quantile(loss, p, names = FALSE, type = 8))
    data.frame(level = p, VaR = var, ES = mean(loss[loss >= var]))
  }))
}

simulate_from_fit <- function(model, fit, n, d) {
  if (model == "Gaussian") {
    cop <- copula::normalCopula(fit$scale[lower.tri(fit$scale)], dim = d, dispstr = "un")
    return(copula::rCopula(n, cop))
  }
  nvmix::rgStudentcopula(n, groupings = fit$groupings, df = fit$df, scale = fit$scale)
}

fit_for_risk <- function(U, candidate_group) {
  d <- ncol(U)
  list(
    Gaussian = list(scale = gaussian_fit_scale(U)),
    t = tryCatch(nvmix::fitgStudentcopula(u = U, groupings = rep(1, d), scale = NULL,
                                          df.init = 5, verbose = FALSE),
                 error = function(e) NULL),
    GTC = tryCatch(nvmix::fitgStudentcopula(u = U, groupings = candidate_group,
                                            scale = NULL,
                                            df.init = rep(5, length(unique(candidate_group))),
                                            verbose = FALSE),
                   error = function(e) NULL)
  )
}

gtc_df_diagnostic <- function(fit, scenario_id, rep_id, spec, eta_eps = 1e-6) {
  if (is.null(fit) || is.null(fit$df)) {
    return(data.frame(
      scenario_id = scenario_id,
      rep = rep_id,
      dgp = spec$dgp,
      scale = spec$scale,
      nu_label = spec$nu_label,
      group_label = spec$group_label,
      group_count = NA_integer_,
      min_nu = NA_real_,
      max_nu = NA_real_,
      df_contrast = NA_real_,
      eta_sd = NA_real_,
      eta_range = NA_real_,
      shrinkage_score = NA_real_,
      eta_clipped = NA,
      stringsAsFactors = FALSE
    ))
  }

  nu <- as.numeric(fit$df)
  eta_raw <- nu - 2
  eta_clipped <- eta_raw <= eta_eps
  eta <- log(pmax(eta_raw, eta_eps))
  data.frame(
    scenario_id = scenario_id,
    rep = rep_id,
    dgp = spec$dgp,
    scale = spec$scale,
    nu_label = spec$nu_label,
    group_label = spec$group_label,
    group_count = length(nu),
    min_nu = min(nu, na.rm = TRUE),
    max_nu = max(nu, na.rm = TRUE),
    df_contrast = max(nu, na.rm = TRUE) - min(nu, na.rm = TRUE),
    eta_sd = if (length(nu) > 1) stats::sd(eta, na.rm = TRUE) else 0,
    eta_range = max(eta, na.rm = TRUE) - min(eta, na.rm = TRUE),
    shrinkage_score = if (length(nu) > 1) stats::sd(eta, na.rm = TRUE) else 0,
    eta_clipped = any(eta_clipped, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

pairwise_tail_table <- function(U, u, true_group) {
  d <- ncol(U)
  idx <- which(upper.tri(matrix(FALSE, d, d)), arr.ind = TRUE)
  tail_prob <- 1 - u
  out <- vector("list", nrow(idx))

  for (k in seq_len(nrow(idx))) {
    i <- idx[k, 1]
    j <- idx[k, 2]
    joint_prob <- mean(U[, i] > u & U[, j] > u)
    chi_u <- joint_prob / tail_prob
    bar_chi_u <- if (joint_prob <= 0 || joint_prob >= 1) {
      NA_real_
    } else {
      2 * log(tail_prob) / log(joint_prob) - 1
    }
    out[[k]] <- data.frame(
      i = i,
      j = j,
      u = u,
      joint_prob = joint_prob,
      chi = chi_u,
      barchi = bar_chi_u,
      pair_type = if (true_group[i] == true_group[j]) "within" else "between",
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, out)
}

summarise_tail_pairs <- function(tbl) {
  data.frame(
    mean_joint_prob = mean(tbl$joint_prob, na.rm = TRUE),
    mean_chi = mean(tbl$chi, na.rm = TRUE),
    median_chi = stats::median(tbl$chi, na.rm = TRUE),
    mean_barchi = mean(tbl$barchi, na.rm = TRUE),
    median_barchi = stats::median(tbl$barchi, na.rm = TRUE),
    within_mean_chi = if (any(tbl$pair_type == "within")) {
      mean(tbl$chi[tbl$pair_type == "within"], na.rm = TRUE)
    } else {
      NA_real_
    },
    between_mean_chi = if (any(tbl$pair_type == "between")) {
      mean(tbl$chi[tbl$pair_type == "between"], na.rm = TRUE)
    } else {
      NA_real_
    },
    within_mean_barchi = if (any(tbl$pair_type == "within")) {
      mean(tbl$barchi[tbl$pair_type == "within"], na.rm = TRUE)
    } else {
      NA_real_
    },
    between_mean_barchi = if (any(tbl$pair_type == "between")) {
      mean(tbl$barchi[tbl$pair_type == "between"], na.rm = TRUE)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

tail_diagnostics <- function(U, scenario_id, rep_id, spec, thresholds,
                             gaussian_ref_reps = 20) {
  obs_pair_rows <- list()
  obs_summary_rows <- list()
  null_mean_chi <- matrix(NA_real_, nrow = gaussian_ref_reps, ncol = length(thresholds))
  null_mean_barchi <- matrix(NA_real_, nrow = gaussian_ref_reps, ncol = length(thresholds))
  gaussian_scale <- gaussian_fit_scale(U)

  for (t_idx in seq_along(thresholds)) {
    u <- thresholds[t_idx]
    pair_tbl <- pairwise_tail_table(U, u = u, true_group = spec$true_group)
    obs_pair_rows[[t_idx]] <- transform(
      pair_tbl,
      scenario_id = scenario_id,
      rep = rep_id,
      dgp = spec$dgp,
      scale = spec$scale,
      nu_label = spec$nu_label,
      group_label = spec$group_label
    )
    obs_summary_rows[[t_idx]] <- cbind(
      data.frame(
        scenario_id = scenario_id,
        rep = rep_id,
        dgp = spec$dgp,
        scale = spec$scale,
        nu_label = spec$nu_label,
        group_label = spec$group_label,
        u = u,
        stringsAsFactors = FALSE
      ),
      summarise_tail_pairs(pair_tbl)
    )
  }

  for (b in seq_len(gaussian_ref_reps)) {
    U_null <- normal_copula_sample(nrow(U), gaussian_scale)
    for (t_idx in seq_along(thresholds)) {
      u <- thresholds[t_idx]
      null_tbl <- pairwise_tail_table(U_null, u = u, true_group = spec$true_group)
      null_mean_chi[b, t_idx] <- mean(null_tbl$chi, na.rm = TRUE)
      null_mean_barchi[b, t_idx] <- mean(null_tbl$barchi, na.rm = TRUE)
    }
  }

  tail_summary <- do.call(rbind, obs_summary_rows)
  tail_summary$gaussian_null_mean_chi <- colMeans(null_mean_chi, na.rm = TRUE)
  tail_summary$gaussian_null_sd_chi <- apply(null_mean_chi, 2, stats::sd, na.rm = TRUE)
  tail_summary$gaussian_null_mean_barchi <- colMeans(null_mean_barchi, na.rm = TRUE)
  tail_summary$gaussian_null_sd_barchi <- apply(null_mean_barchi, 2, stats::sd, na.rm = TRUE)
  tail_summary$tail_gaussian_diff <- tail_summary$mean_chi - tail_summary$gaussian_null_mean_chi
  tail_summary$tail_gaussian_residual <- tail_summary$tail_gaussian_diff /
    pmax(tail_summary$gaussian_null_sd_chi, 1e-6)
  tail_summary$tail_gaussian_barchi_residual <-
    (tail_summary$mean_barchi - tail_summary$gaussian_null_mean_barchi) /
    pmax(tail_summary$gaussian_null_sd_barchi, 1e-6)

  screen_row <- data.frame(
    scenario_id = scenario_id,
    rep = rep_id,
    dgp = spec$dgp,
    scale = spec$scale,
    nu_label = spec$nu_label,
    group_label = spec$group_label,
    max_tail_gaussian_residual = max(tail_summary$tail_gaussian_residual, na.rm = TRUE),
    max_tail_gaussian_barchi_residual =
      max(tail_summary$tail_gaussian_barchi_residual, na.rm = TRUE),
    tail_u_at_max = tail_summary$u[which.max(tail_summary$tail_gaussian_residual)],
    chi_at_highest_u = tail_summary$mean_chi[which.max(tail_summary$u)],
    barchi_at_highest_u = tail_summary$mean_barchi[which.max(tail_summary$u)],
    stringsAsFactors = FALSE
  )

  list(
    summary = tail_summary,
    pairwise = do.call(rbind, obs_pair_rows),
    screen = screen_row
  )
}

ar_distance_once <- function(U, variant = "C02_V07_V04", q = 0.5, a = 0.5) {
  if (!identical(variant, "C02_V07_V04")) {
    return(ar_codex_variant_distance_once(U, variant_id = variant, q = q)$D)
  }

  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  D <- matrix(0, d, d)
  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse" else "folded"
      cnt <- ar_codex_pair_counts(U[, i], U[, j], q = max(q, 0.6), region = region)
      ell <- ar_codex_safe_log_ratio(cnt["A"], cnt["B"], a = a)
      se <- ar_codex_safe_se(cnt["A"], cnt["B"], a = a)
      D[i, j] <- D[j, i] <- max(0, abs(ell) - se)
    }
  }
  diag(D) <- 0
  ar_codex_symmetrise_distance(D)
}

bootstrap_ar <- function(U, B, variant = "C02_V07_V04", q = 0.5) {
  n <- nrow(U)
  d <- ncol(U)
  D_arr <- array(NA_real_, dim = c(d, d, B))
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    D_arr[, , b] <- ar_distance_once(U[idx, , drop = FALSE], variant = variant, q = q)
  }
  list(
    D_arr = D_arr,
    median = apply(D_arr, c(1, 2), stats::median, na.rm = TRUE),
    q75 = apply(D_arr, c(1, 2), stats::quantile, probs = 0.75, na.rm = TRUE),
    q95 = apply(D_arr, c(1, 2), stats::quantile, probs = 0.95, na.rm = TRUE)
  )
}

consensus_entropy_from_bootstrap <- function(D_arr, true_group, k = 2) {
  d <- dim(D_arr)[1]
  B <- dim(D_arr)[3]
  same_arr <- array(NA_real_, dim = c(d, d, B))

  for (b in seq_len(B)) {
    D <- ar_codex_symmetrise_distance(D_arr[, , b])
    hc <- stats::hclust(stats::as.dist(D), method = "average")
    cl <- stats::cutree(hc, k = k)
    same_arr[, , b] <- outer(cl, cl, "==") * 1
  }

  C <- apply(same_arr, c(1, 2), mean, na.rm = TRUE)
  C <- pmin(pmax(C, 0), 1)
  H <- -(C * log(pmax(C, .Machine$double.eps)) +
           (1 - C) * log(pmax(1 - C, .Machine$double.eps))) / log(2)
  diag(C) <- 1
  diag(H) <- 0

  upper_idx <- upper.tri(C)
  mean_entropy <- mean(H[upper_idx], na.rm = TRUE)
  same_true <- outer(true_group, true_group, "==")
  within_idx <- upper_idx & same_true
  between_idx <- upper_idx & !same_true
  if (sum(within_idx) > 0 && sum(between_idx) > 0) {
    consensus_contrast <- mean(C[within_idx], na.rm = TRUE) - mean(C[between_idx], na.rm = TRUE)
  } else {
    consensus_contrast <- 0
  }

  list(
    consensus = C,
    entropy = H,
    mean_entropy = mean_entropy,
    consensus_contrast = consensus_contrast,
    stable_block_score = consensus_contrast * (1 - mean_entropy)
  )
}

exchangeability_table <- function(U, q = 0.5, a = 0.5) {
  cnt <- ar_codex_count_matrices(U, q = q, region = "existing")
  ell <- ar_codex_safe_log_ratio(cnt$A, cnt$B, a = a)
  se <- ar_codex_safe_se(cnt$A, cnt$B, a = a)
  z <- ell / se
  p <- 2 * stats::pnorm(-abs(z))
  idx <- which(upper.tri(p), arr.ind = TRUE)
  p_adj <- stats::p.adjust(p[idx], method = "BH")
  data.frame(i = idx[, 1], j = idx[, 2], z = z[idx], p = p[idx], p_adj = p_adj)
}

k_curve_from_distance <- function(D, k_values = 1:4) {
  hc <- stats::hclust(stats::as.dist(D), method = "average")
  data.frame(k = k_values, WCSS = vapply(k_values, function(k) {
    cl <- stats::cutree(hc, k = k)
    sum(vapply(split(seq_along(cl), cl), function(idx) {
      if (length(idx) <= 1) {
        return(0)
      }
      vals <- D[idx, idx, drop = FALSE]
      sum(vals[upper.tri(vals)]^2)
    }, numeric(1)))
  }, numeric(1)))
}

matrix_to_long <- function(M, scenario_id, rep_id, statistic, method) {
  data.frame(
    scenario_id = scenario_id,
    rep = rep_id,
    method = method,
    statistic = statistic,
    row = rep(seq_len(nrow(M)), times = ncol(M)),
    col = rep(seq_len(ncol(M)), each = nrow(M)),
    value = as.vector(M)
  )
}

make_scenarios <- function(d = 6) {
  balanced_group <- c(1, 1, 1, 2, 2, 2)
  patterns <- c("equicorrelation", "AR1")
  scenarios <- list()
  add <- function(spec) {
    scenarios[[length(scenarios) + 1L]] <<- spec
  }

  for (pattern in patterns) {
    rho <- 0.7
    ar1_rho <- 0.75
    P <- make_scale(d, pattern = pattern, rho = rho, ar1_rho = ar1_rho)
    scale_label <- if (identical(pattern, "equicorrelation")) {
      paste0("equi_", rho)
    } else if (identical(pattern, "AR1")) {
      paste0("AR1_", ar1_rho)
    } else {
      format_scale_label(pattern)
    }
    add(list(
      dgp = "Gaussian",
      label = paste("Gaussian", scale_label, sep = "_"),
      scale_matrix = P,
      true_group = rep(1, d),
      candidate_group = balanced_group,
      scale = scale_label,
      nu = NA_real_,
      nu_label = "none",
      group_label = "none"
    ))

    for (nu in c(3, 8)) {
      add(list(
        dgp = "t",
        label = paste("t", nu, scale_label, sep = "_"),
        scale_matrix = P,
        true_group = rep(1, d),
        candidate_group = balanced_group,
        scale = scale_label,
        nu = nu,
        nu_label = as.character(nu),
        group_label = "none"
      ))
    }

    add(list(
      dgp = "GTC",
      label = paste("GTC", "2-8", "balanced", scale_label, sep = "_"),
      scale_matrix = P,
      true_group = balanced_group,
      candidate_group = balanced_group,
      scale = scale_label,
      nu = c(2, 8),
      nu_label = "2,8",
      group_label = "balanced"
    ))
  }

  scenarios
}

run_ch3_smoke <- function(output_path = file.path("scripts", "chapter3", "data", "ch3_smoke_results.rds"),
                          seed = env_int("CH3_SMOKE_SEED", 260626),
                          n = env_int("CH3_SMOKE_N", 500),
                          reps = env_int("CH3_SMOKE_R", 5),
                          B = env_int("CH3_SMOKE_B", 50),
                          risk_n = env_int("CH3_SMOKE_RISK_N", 3000),
                          truth_n = env_int("CH3_SMOKE_TRUTH_N", 20000),
                          tail_thresholds = env_num_vec("CH3_SMOKE_TAIL_U", c(0.85, 0.9, 0.95)),
                          gaussian_ref_reps = env_int("CH3_SMOKE_TAIL_GAUSS_B", 20),
                          k_values = seq_len(env_int("CH3_SMOKE_K_MAX", 4)),
                          scenario_limit = env_int("CH3_SMOKE_SCENARIO_LIMIT", NA_integer_),
                          grid = env_chr("CH3_SMOKE_GRID", "smoke")) {
  set.seed(seed)
  start_time <- Sys.time()
  if (!grepl("^/", output_path)) {
    output_path <- file.path(project_root, output_path)
  }
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

  scenarios <- make_scenarios(d = 6)
  if (!is.na(scenario_limit)) {
    scenarios <- scenarios[seq_len(min(scenario_limit, length(scenarios)))]
  }

  log_progress(
    "Starting chapter 3 smoke data generation: scenarios=", length(scenarios),
    ", reps=", reps, ", B=", B, ", n=", n, ", truth_n=", truth_n,
    ", risk_n=", risk_n, ", tail_u=", paste(tail_thresholds, collapse = ","),
    start_time = start_time
  )
  log_progress("Output path: ", output_path, start_time = start_time)

  model_rows <- list()
  df_diagnostic_rows <- list()
  risk_rows <- list()
  ar_rows <- list()
  ar_bootstrap <- list()
  consensus_rows <- list()
  consensus_summary_rows <- list()
  exchange_rows <- list()
  k_rows <- list()
  truth_risk_rows <- list()
  tail_summary_rows <- list()
  tail_pairwise_rows <- list()
  tail_screen_rows <- list()
  timing_rows <- list()

  for (s in seq_along(scenarios)) {
    spec <- scenarios[[s]]
    scenario_id <- spec$label
    log_progress(sprintf("Scenario %d/%d start: %s", s, length(scenarios), scenario_id),
                 start_time = start_time)

    truth_timer <- proc.time()[["elapsed"]]
    U_truth <- simulate_scenario(spec, truth_n)
    truth_risk <- risk_from_u(U_truth)
    truth_risk_rows[[length(truth_risk_rows) + 1L]] <- transform(
      truth_risk,
      scenario_id = scenario_id, dgp = spec$dgp, scale = spec$scale,
      nu_label = spec$nu_label, group_label = spec$group_label
    )
    log_progress(sprintf("Scenario %d/%d: truth benchmark finished in %.1fs",
                         s, length(scenarios), elapsed_seconds(truth_timer)),
                 start_time = start_time)

    for (r in seq_len(reps)) {
      rep_timer <- proc.time()[["elapsed"]]
      log_progress(sprintf("Scenario %d/%d rep %d/%d: simulate data",
                           s, length(scenarios), r, reps),
                   start_time = start_time)
      U <- simulate_scenario(spec, n)

      fit_timer <- proc.time()[["elapsed"]]
      fits <- fit_model_set(U, spec$candidate_group)
      fit_sec <- elapsed_seconds(fit_timer)
      model_df <- do.call(rbind, fits[c("Gaussian", "t", "GTC")])
      model_df <- as.data.frame(model_df, stringsAsFactors = FALSE)
      numeric_cols <- c("loglik", "npar", "AIC", "BIC", "converged")
      model_df[numeric_cols] <- lapply(model_df[numeric_cols], as.numeric)
      model_rows[[length(model_rows) + 1L]] <- transform(
        model_df,
        scenario_id = scenario_id, rep = r, dgp = spec$dgp, scale = spec$scale,
        nu_label = spec$nu_label, group_label = spec$group_label
      )
      df_diagnostic_rows[[length(df_diagnostic_rows) + 1L]] <- gtc_df_diagnostic(
        fits$gtc_fit, scenario_id, r, spec
      )

      risk_timer <- proc.time()[["elapsed"]]
      risk_fits <- fit_for_risk(U, spec$candidate_group)
      for (model in names(risk_fits)) {
        fit <- risk_fits[[model]]
        if (is.null(fit)) {
          next
        }
        U_fit <- simulate_from_fit(model, fit, risk_n, ncol(U))
        risk_rows[[length(risk_rows) + 1L]] <- transform(
          risk_from_u(U_fit),
          scenario_id = scenario_id, rep = r, dgp = spec$dgp, scale = spec$scale,
          nu_label = spec$nu_label, group_label = spec$group_label, model = model
        )
      }
      risk_sec <- elapsed_seconds(risk_timer)

      tail_timer <- proc.time()[["elapsed"]]
      tail_diag <- tail_diagnostics(
        U = U,
        scenario_id = scenario_id,
        rep_id = r,
        spec = spec,
        thresholds = tail_thresholds,
        gaussian_ref_reps = gaussian_ref_reps
      )
      tail_sec <- elapsed_seconds(tail_timer)
      tail_summary_rows[[length(tail_summary_rows) + 1L]] <- tail_diag$summary
      tail_pairwise_rows[[length(tail_pairwise_rows) + 1L]] <- tail_diag$pairwise
      tail_screen_rows[[length(tail_screen_rows) + 1L]] <- tail_diag$screen

      ar_timer <- proc.time()[["elapsed"]]
      ar_method <- "C02_V07_V04"
      ar <- bootstrap_ar(U, B = B, variant = ar_method)
      ar_sec <- elapsed_seconds(ar_timer)
      ar_bootstrap[[paste(scenario_id, r, ar_method, sep = "__")]] <- list(
        scenario_id = scenario_id,
        rep = r,
        method = ar_method,
        D_arr = ar$D_arr,
        D_median = ar$median
      )
      ar_rows[[length(ar_rows) + 1L]] <- rbind(
        matrix_to_long(ar$median, scenario_id, r, "median", ar_method),
        matrix_to_long(ar$q75, scenario_id, r, "q75", ar_method),
        matrix_to_long(ar$q95, scenario_id, r, "q95", ar_method)
      )

      consensus_timer <- proc.time()[["elapsed"]]
      consensus <- consensus_entropy_from_bootstrap(ar$D_arr, spec$true_group, k = 2)
      consensus_sec <- elapsed_seconds(consensus_timer)
      consensus_rows[[length(consensus_rows) + 1L]] <- rbind(
        matrix_to_long(consensus$consensus, scenario_id, r, "consensus", ar_method),
        matrix_to_long(consensus$entropy, scenario_id, r, "entropy", ar_method)
      )
      consensus_summary_rows[[length(consensus_summary_rows) + 1L]] <- data.frame(
        scenario_id = scenario_id,
        rep = r,
        method = ar_method,
        k = 2,
        dgp = spec$dgp,
        scale = spec$scale,
        nu_label = spec$nu_label,
        group_label = spec$group_label,
        mean_entropy = consensus$mean_entropy,
        consensus_contrast = consensus$consensus_contrast,
        stable_block_score = consensus$stable_block_score,
        stringsAsFactors = FALSE
      )

      exch_timer <- proc.time()[["elapsed"]]
      exch <- exchangeability_table(U)
      exchange_sec <- elapsed_seconds(exch_timer)
      exchange_rows[[length(exchange_rows) + 1L]] <- transform(
        exch,
        scenario_id = scenario_id, rep = r, dgp = spec$dgp, scale = spec$scale,
        nu_label = spec$nu_label, group_label = spec$group_label,
        reject_5pct = p_adj < 0.05
      )

      k_curve <- k_curve_from_distance(ar$median, k_values = k_values)
      cluster2 <- stats::cutree(stats::hclust(stats::as.dist(ar$median), method = "average"), k = 2)
      ari <- if (length(unique(spec$true_group)) > 1) {
        mclust::adjustedRandIndex(spec$true_group, cluster2)
      } else {
        NA_real_
      }
      k_rows[[length(k_rows) + 1L]] <- transform(
        k_curve,
        scenario_id = scenario_id, rep = r, dgp = spec$dgp, scale = spec$scale,
        nu_label = spec$nu_label, group_label = spec$group_label, ARI_k2 = ari
      )

      timing_rows[[length(timing_rows) + 1L]] <- data.frame(
        scenario_id = scenario_id,
        rep = r,
        dgp = spec$dgp,
        scale = spec$scale,
        nu_label = spec$nu_label,
        group_label = spec$group_label,
        fit_sec = fit_sec,
        risk_sec = risk_sec,
        tail_sec = tail_sec,
        ar_sec = ar_sec,
        consensus_sec = consensus_sec,
        exchange_sec = exchange_sec,
        total_sec = elapsed_seconds(rep_timer),
        stringsAsFactors = FALSE
      )

      log_progress(sprintf("Scenario %d/%d rep %d/%d finished in %.1fs",
                           s, length(scenarios), r, reps, elapsed_seconds(rep_timer)),
                   start_time = start_time)
    }
    log_progress(sprintf("Scenario %d/%d finished: %s", s, length(scenarios), scenario_id),
                 start_time = start_time)
  }

  object <- list(
    config = list(
      seed = seed,
      n = n,
      reps = reps,
      B = B,
      risk_n = risk_n,
      truth_n = truth_n,
      tail_thresholds = tail_thresholds,
      tail_gaussian_ref_reps = gaussian_ref_reps,
      k_values = k_values,
      grid = grid,
      ar_method = "C02_V07_V04",
      ar_statistic = "median",
      generated_at = Sys.time()
    ),
    scenarios = scenarios,
    model_results = do.call(rbind, model_rows),
    df_diagnostics = do.call(rbind, df_diagnostic_rows),
    risk_results = do.call(rbind, risk_rows),
    truth_risk = do.call(rbind, truth_risk_rows),
    tail_summary = do.call(rbind, tail_summary_rows),
    tail_pairwise = do.call(rbind, tail_pairwise_rows),
    tail_screen = do.call(rbind, tail_screen_rows),
    timing_results = do.call(rbind, timing_rows),
    ar_long = do.call(rbind, ar_rows),
    ar_bootstrap = ar_bootstrap,
    consensus_long = do.call(rbind, consensus_rows),
    consensus_summary = do.call(rbind, consensus_summary_rows),
    exchangeability = do.call(rbind, exchange_rows),
    k_curves = do.call(rbind, k_rows)
  )
  saveRDS(object, output_path)
  log_progress("Saved smoke data RDS", start_time = start_time)
  invisible(output_path)
}

if (identical(Sys.getenv("CH3_SMOKE_AUTORUN"), "true")) {
  run_ch3_smoke()
}
