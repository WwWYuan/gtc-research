## Compute theoretical C02_V07_V04 values for AR3 plots.
##
## This script is intentionally standalone and does not source or modify
## scripts/chapter4/AR_Codex/R/. It uses a local triangular nwse definition.
## The region probabilities are deterministic Gauss-Legendre quadrature
## integrals of nvmix::dgStudentcopula().
##
## Usage:
##   Rscript Script/chapter4/AR3/compute_C02_V07_V04_theoretical.R
##   AR3_RUN_MODE=smoke Rscript Script/chapter4/AR3/compute_C02_V07_V04_theoretical.R

suppressPackageStartupMessages({
  library(nvmix)
})

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
this_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else "Script/chapter4/AR3/compute_C02_V07_V04_theoretical.R"
script_dir <- dirname(normalizePath(this_file, mustWork = FALSE))
data_dir <- file.path(script_dir, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

run_mode <- tolower(Sys.getenv("AR3_RUN_MODE", unset = "production"))
if (!run_mode %in% c("production", "smoke")) {
  stop("AR3_RUN_MODE must be 'production' or 'smoke'.", call. = FALSE)
}

q <- 0.6
lo <- 1 - q
eps <- 1e-8
checkpoint_every <- as.integer(Sys.getenv("AR3_CHECKPOINT_EVERY", unset = "25"))
quad_n <- as.integer(Sys.getenv("AR3_QUAD_N", unset = ifelse(run_mode == "smoke", "11", "31")))

if (run_mode == "smoke") {
  nu_grid <- c(2, 5, 8, 15)
  rho_grid <- c(-0.5, 0, 0.5)
  nu2_grid <- c(2, 5, 8, 15)
} else {
  nu_grid <- seq(2, 15, by = 0.5)
  rho_grid <- seq(-0.9, 0.9, by = 0.05)
  nu2_grid <- seq(2, 15, by = 0.5)
}

surface_rhos <- c(0.5, -0.5)
line_pairs <- data.frame(
  nu1 = c(2, 2, 2, 2),
  nu2 = c(2, 5, 8, 15)
)
line_nu1_values <- c(2, 5, 8, 15)

final_rds <- file.path(data_dir, "C02_V07_V04_theoretical_grid.rds")
final_csv <- file.path(data_dir, "C02_V07_V04_theoretical_grid.csv")
checkpoint_rds <- file.path(data_dir, "C02_V07_V04_theoretical_grid_checkpoint.rds")

make_key <- function(rho, nu1, nu2) {
  paste(sprintf("%.10f", rho), sprintf("%.10f", nu1), sprintf("%.10f", nu2), sep = "|")
}

build_parameter_grid <- function() {
  surface <- expand.grid(
    rho = surface_rhos,
    nu1 = nu_grid,
    nu2 = nu_grid,
    KEEP.OUT.ATTRS = FALSE
  )

  rho_lines <- do.call(
    rbind,
    lapply(seq_len(nrow(line_pairs)), function(i) {
      data.frame(
        rho = rho_grid,
        nu1 = line_pairs$nu1[i],
        nu2 = line_pairs$nu2[i]
      )
    })
  )

  nu2_lines <- expand.grid(
    rho = 0.5,
    nu1 = line_nu1_values,
    nu2 = nu2_grid,
    KEEP.OUT.ATTRS = FALSE
  )

  grid <- unique(rbind(surface, rho_lines, nu2_lines))
  grid <- grid[order(grid$rho, grid$nu1, grid$nu2), ]
  rownames(grid) <- NULL
  grid$key <- make_key(grid$rho, grid$nu1, grid$nu2)
  grid
}

copula_density <- function(x, y, df, Sigma) {
  x <- pmin(pmax(x, eps), 1 - eps)
  y <- pmin(pmax(y, eps), 1 - eps)
  nvmix::dgStudentcopula(
    cbind(x, y),
    groupings = c(1, 2),
    df = df,
    scale = Sigma,
    verbose = FALSE
  )
}

gauss_legendre_rule <- local({
  cache <- new.env(parent = emptyenv())
  function(n) {
    key <- as.character(n)
    if (exists(key, envir = cache, inherits = FALSE)) {
      return(get(key, envir = cache, inherits = FALSE))
    }
    i <- seq_len(n - 1L)
    beta <- i / sqrt(4 * i^2 - 1)
    J <- matrix(0, n, n)
    J[cbind(i, i + 1L)] <- beta
    J[cbind(i + 1L, i)] <- beta
    eig <- eigen(J, symmetric = TRUE)
    ord <- order(eig$values)
    nodes <- eig$values[ord]
    weights <- 2 * eig$vectors[1, ord]^2
    out <- list(nodes = nodes, weights = weights)
    assign(key, out, envir = cache)
    out
  }
})

scale_rule <- function(rule, lower, upper) {
  center <- (upper + lower) / 2
  half_width <- (upper - lower) / 2
  list(
    nodes = center + half_width * rule$nodes,
    weights = half_width * rule$weights
  )
}

integrate_region <- function(x_lower, x_upper, y_lower_fun, y_upper_fun, df, Sigma) {
  x_lower <- max(x_lower, eps)
  x_upper <- min(x_upper, 1 - eps)
  if (!is.finite(x_lower) || !is.finite(x_upper) || x_upper <= x_lower) {
    return(0)
  }

  rule <- gauss_legendre_rule(quad_n)
  x_rule <- scale_rule(rule, x_lower, x_upper)
  total <- 0

  for (k in seq_along(x_rule$nodes)) {
    xx <- x_rule$nodes[k]
    y_lower <- max(y_lower_fun(xx), eps)
    y_upper <- min(y_upper_fun(xx), 1 - eps)
    if (!is.finite(y_lower) || !is.finite(y_upper) || y_upper <= y_lower) {
      next
    }

    y_rule <- scale_rule(rule, y_lower, y_upper)
    dens <- copula_density(rep(xx, length(y_rule$nodes)), y_rule$nodes, df, Sigma)
    total <- total + x_rule$weights[k] * sum(y_rule$weights * dens)
  }

  as.numeric(total)
}

compute_folded_probs <- function(df, Sigma) {
  A_upper <- integrate_region(q, 1, function(x) x, function(x) 1, df, Sigma)
  A_lower <- integrate_region(0, lo, function(x) 0, function(x) x, df, Sigma)
  B_upper <- integrate_region(q, 1, function(x) q, function(x) x, df, Sigma)
  B_lower <- integrate_region(0, lo, function(x) x, function(x) lo, df, Sigma)

  c(A_prob = A_upper + A_lower, B_prob = B_upper + B_lower)
}

compute_nwse_new_probs <- function(df, Sigma) {
  A1 <- integrate_region(0, lo, function(x) 1 - x, function(x) 1, df, Sigma)
  A2 <- integrate_region(q, 1, function(x) 0, function(x) 1 - x, df, Sigma)
  B1 <- integrate_region(q, 1, function(x) 1 - x, function(x) lo, df, Sigma)
  B2 <- integrate_region(0, lo, function(x) q, function(x) 1 - x, df, Sigma)

  c(A_prob = A1 + A2, B_prob = B1 + B2)
}

compute_one <- function(rho, nu1, nu2) {
  df <- c(nu1, nu2)
  Sigma <- matrix(c(1, rho, rho, 1), nrow = 2)
  region <- if (rho < 0) "nwse_new" else "folded"
  probs <- if (rho < 0) {
    compute_nwse_new_probs(df, Sigma)
  } else {
    compute_folded_probs(df, Sigma)
  }

  if (any(!is.finite(probs)) || any(probs <= 0)) {
    log_ratio <- NA_real_
    distance <- NA_real_
  } else {
    log_ratio <- log(probs[["A_prob"]] / probs[["B_prob"]])
    distance <- abs(log_ratio)
  }

  data.frame(
    rho = rho,
    nu1 = nu1,
    nu2 = nu2,
    q = q,
    lo = lo,
    region = region,
    A_prob = unname(probs[["A_prob"]]),
    B_prob = unname(probs[["B_prob"]]),
    log_ratio = log_ratio,
    distance = distance,
    stringsAsFactors = FALSE
  )
}

load_existing <- function() {
  path <- if (file.exists(final_rds)) final_rds else checkpoint_rds
  if (!file.exists(path)) {
    return(data.frame())
  }
  out <- readRDS(path)
  if (!"error" %in% names(out)) {
    out$error <- NA_character_
  }
  out$key <- make_key(out$rho, out$nu1, out$nu2)
  out
}

save_results <- function(results, checkpoint = FALSE) {
  results$key <- NULL
  saveRDS(results, if (checkpoint) checkpoint_rds else final_rds)
  if (!checkpoint) {
    utils::write.csv(results, final_csv, row.names = FALSE)
  }
}

format_seconds <- function(seconds) {
  if (!is.finite(seconds)) return("NA")
  seconds <- as.numeric(seconds)
  h <- floor(seconds / 3600)
  m <- floor((seconds %% 3600) / 60)
  s <- round(seconds %% 60)
  sprintf("%02d:%02d:%02d", h, m, s)
}

param_grid <- build_parameter_grid()
existing <- load_existing()
done_keys <- if (nrow(existing)) unique(existing$key) else character()
todo <- param_grid[!param_grid$key %in% done_keys, ]

cat("AR3 theoretical C02_V07_V04 computation\n")
cat("  mode:", run_mode, "\n")
cat("  q:", q, "lo:", lo, "\n")
cat("  quadrature nodes per dimension:", quad_n, "\n")
cat("  total points:", nrow(param_grid), "\n")
cat("  already complete:", length(done_keys), "\n")
cat("  remaining:", nrow(todo), "\n")
cat("  output:", final_rds, "\n\n")

results <- existing
start_time <- proc.time()[["elapsed"]]

if (nrow(todo) > 0) {
  for (idx in seq_len(nrow(todo))) {
    row <- todo[idx, ]
    one_start <- proc.time()[["elapsed"]]
    one <- tryCatch(
      compute_one(row$rho, row$nu1, row$nu2),
      error = function(e) {
        data.frame(
          rho = row$rho,
          nu1 = row$nu1,
          nu2 = row$nu2,
          q = q,
          lo = lo,
          region = if (row$rho < 0) "nwse_new" else "folded",
          A_prob = NA_real_,
          B_prob = NA_real_,
          log_ratio = NA_real_,
          distance = NA_real_,
          error = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )
    if (!"error" %in% names(one)) one$error <- NA_character_
    one$key <- row$key
    results <- rbind(results, one)

    elapsed <- proc.time()[["elapsed"]] - start_time
    avg <- elapsed / idx
    eta <- avg * (nrow(todo) - idx)
    point_elapsed <- proc.time()[["elapsed"]] - one_start
    total_done <- length(done_keys) + idx

    cat(sprintf(
      "[%d/%d | new %d/%d] rho=% .2f nu1=%4.1f nu2=%4.1f region=%s distance=%s point=%s elapsed=%s eta=%s\n",
      total_done,
      nrow(param_grid),
      idx,
      nrow(todo),
      row$rho,
      row$nu1,
      row$nu2,
      one$region,
      ifelse(is.finite(one$distance), sprintf("%.8f", one$distance), "NA"),
      format_seconds(point_elapsed),
      format_seconds(elapsed),
      format_seconds(eta)
    ))

    if (idx %% checkpoint_every == 0 || idx == nrow(todo)) {
      results <- results[!duplicated(results$key, fromLast = TRUE), ]
      save_results(results, checkpoint = TRUE)
      cat("  checkpoint saved:", checkpoint_rds, "\n")
    }
  }
}

results <- results[match(param_grid$key, results$key), ]
bad <- !is.finite(results$A_prob) | !is.finite(results$B_prob) | !is.finite(results$distance)
if (any(bad)) {
  cat("\nWARNING: non-finite rows found:", sum(bad), "\n")
  print(results[bad, c("rho", "nu1", "nu2", "region", "A_prob", "B_prob", "distance", "error")])
}

save_results(results, checkpoint = FALSE)
cat("\nFinal outputs written:\n")
cat("  ", final_rds, "\n", sep = "")
cat("  ", final_csv, "\n", sep = "")
