#!/usr/bin/env Rscript
# Resumable parallel implementation of oracle_ceiling_contract.md Stage O1.
# It deliberately has a separate output root and never touches the legacy
# run_oracle_ceiling.R process or its outputs.
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_o1_parallel.R smoke
#   GTC_ORACLE_O1_CORES=6 Rscript scripts/chapter4/v4_GTCScreening/run_oracle_o1_parallel.R o1
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_o1_parallel.R merge

suppressPackageStartupMessages({ library(nvmix); library(Matrix); library(parallel) })

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
if (!file.exists(file.path(root, "THESIS_STATE.md"))) stop("Cannot locate project root containing THESIS_STATE.md", call. = FALSE)
setwd(root)
source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

mode <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[[1]] else "smoke"
stopifnot(mode %in% c("smoke", "o1", "merge"))
smoke <- identical(mode, "smoke")

BASE <- 20260712L
d <- 6L
S0 <- c(1L, 1L, 1L, 2L, 2L, 2L)
q_values <- c(.60, .75, .80, .95)
alphas <- c(.05, .10)
qc_default_threshold <- .10
qc_relaxed_threshold <- .20
chunk_size <- if (smoke) 2L else 25L
default_cores <- if (smoke) 2L else 6L
cores <- as.integer(Sys.getenv("GTC_ORACLE_O1_CORES", unset = as.character(default_cores)))
if (is.na(cores) || cores < 1L) cores <- default_cores
available_cores <- parallel::detectCores(logical = TRUE)
if (is.na(available_cores)) available_cores <- 1L
cores <- max(1L, min(cores, available_cores - 4L))
density_control <- list(method = "sobol", dnvmix.reltol = .001, dnvmix.doAdapt = TRUE)

if (smoke) {
  L_KL <- 80L; M0 <- 4L; R0 <- 4L; R1 <- 4L
} else {
  L_KL <- 50000L; M0 <- 3000L; R0 <- 1000L; R1 <- 1000L
}

out_root <- file.path("scripts", "chapter4", "v4_GTCScreening", "results", "oracle_o1_parallel", mode)
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(out_root, "run.log")
log_con <- file(log_path, open = "at")
on.exit(close(log_con), add = TRUE)
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
  flush(log_con)
}
atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".csv")
  utils::write.csv(x, tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}
atomic_save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".rds")
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}
state_columns <- c("stage", "scope", "family_id", "cell_id", "hypothesis", "chunk_id",
                   "status", "message", "qc_threshold", "noise_gap_ratio", "path", "updated_at")
state_path <- function(scope, id) file.path(out_root, "states", scope, paste0(id, ".csv"))
write_state <- function(scope, id, status, message = "", family_id = NA_integer_, cell_id = NA_integer_,
                        hypothesis = NA_character_, chunk_id = NA_integer_, qc_threshold = NA_real_,
                        noise_gap_ratio = NA_real_, path = NA_character_) {
  row <- data.frame(stage = "O1", scope = scope, family_id = family_id, cell_id = cell_id,
    hypothesis = hypothesis, chunk_id = chunk_id, status = status, message = message,
    qc_threshold = qc_threshold, noise_gap_ratio = noise_gap_ratio, path = path,
    updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), stringsAsFactors = FALSE)
  atomic_write_csv(row[, state_columns], state_path(scope, id))
}
collect_states <- function() {
  paths <- list.files(file.path(out_root, "states"), recursive = TRUE, full.names = TRUE, pattern = "\\.csv$")
  if (!length(paths)) return(data.frame(matrix(ncol = length(state_columns), nrow = 0L, dimnames = list(NULL, state_columns))))
  do.call(rbind, lapply(paths, utils::read.csv, stringsAsFactors = FALSE))[, state_columns]
}

make_equicorr <- function(rho) { x <- matrix(rho, d, d); diag(x) <- 1; x }
seed_of <- function(id, stream, rep = 0L) as.integer(BASE + id * 100000000L + stream * 100000L + rep)
gen_gtc <- function(N, Sigma, nu1, nu2) nvmix::rgStudentcopula(N, groupings = S0, df = c(nu1, nu2), scale = Sigma)
gen_t <- function(N, Sigma, nu) nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
log_dens <- function(U, grouping, df, Sigma, seed) {
  set.seed(seed)
  x <- nvmix::dgStudentcopula(U, groupings = grouping, df = df, scale = Sigma,
                               control = density_control, verbose = FALSE, log = TRUE)
  if (any(!is.finite(x))) stop("Non-finite copula log density.", call. = FALSE)
  x
}
nearest_corr <- function(x) {
  x <- (x + t(x)) / 2; diag(x) <- 1
  as.matrix(Matrix::nearPD(x, corr = TRUE, keepDiag = TRUE)$mat)
}
tau_scale <- function(U) nearest_corr(sin(pi * suppressWarnings(stats::cor(U, method = "kendall")) / 2))
ci_exact <- function(k, n) unname(stats::binom.test(k, n)$conf.int)
auc_of <- function(x1, x0) {
  r <- rank(c(x1, x0)); n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

make_cells <- function() {
  if (smoke) return(list(list(id = 1L, family_id = 1L, pseudo_seed_id = 1L, nu1 = 2, nu2 = 8, rho = .7, N = 40L)))
  out <- list(); family_id <- 0L; cell_id <- 0L
  for (dfs in list(c(2, 8), c(5, 8), c(8, 15))) for (rho in c(.3, .7)) {
    family_id <- family_id + 1L
    for (N in c(500L, 1000L)) {
      cell_id <- cell_id + 1L
      out[[cell_id]] <- list(id = cell_id, family_id = family_id,
        # The legacy runner estimates each family on its first (N=500) cell.
        # Retaining that cell id makes pseudo-true MC seeds bitwise comparable.
        pseudo_seed_id = cell_id - as.integer(N == 1000L),
        nu1 = dfs[[1]], nu2 = dfs[[2]], rho = rho, N = N)
    }
  }
  out
}
cells <- make_cells()

count_probabilities <- function(U, q) {
  pairs <- utils::combn(d, 2)
  out <- matrix(NA_real_, ncol(pairs), 3)
  for (k in seq_len(ncol(pairs))) {
    ab <- folded_pair_counts(U[, pairs[1, k]], U[, pairs[2, k]], q)
    out[k, ] <- (c(ab[["A"]], ab[["B"]], nrow(U) - sum(ab)) + .5) / (nrow(U) + 1.5)
  }
  out
}
count_scores <- function(U, p1, p0) {
  pairs <- utils::combn(d, 2); score <- sparse <- numeric(length(q_values))
  names(score) <- names(sparse) <- format(q_values, nsmall = 2)
  for (qi in seq_along(q_values)) {
    counts <- matrix(0, ncol(pairs), 3)
    for (k in seq_len(ncol(pairs))) {
      ab <- folded_pair_counts(U[, pairs[1, k]], U[, pairs[2, k]], q_values[[qi]])
      counts[k, ] <- c(ab[["A"]], ab[["B"]], nrow(U) - sum(ab))
    }
    score[[qi]] <- sum(counts * log(p1[[qi]] / p0[[qi]]))
    sparse[[qi]] <- mean(apply(counts[, 1:2, drop = FALSE], 1, min) < 5)
  }
  list(score = score, sparse = sparse)
}
c02_scores <- function(U) {
  pw <- gtc_pairwise(U, q = .6, a = .5); pairs <- utils::combn(d, 2)
  between <- S0[pairs[1, ]] != S0[pairs[2, ]]
  stopifnot(sum(between) == 9L)
  list(chi2 = sum(pw$z^2), between = sum(pw$z[between]^2),
       sparse = mean(vapply(seq_len(ncol(pairs)), function(k) min(folded_pair_counts(U[, pairs[1, k]], U[, pairs[2, k]], .6)) < 5, logical(1))))
}

one_dim_pseudotrue <- function(U, gtc_sigma, null_sigma, cell, label) {
  t0 <- Sys.time()
  lg <- log_dens(U, S0, c(cell$nu1, cell$nu2), gtc_sigma, seed_of(cell$pseudo_seed_id, 10L))
  if (max(abs(lg - log_dens(U, S0, c(cell$nu1, cell$nu2), gtc_sigma, seed_of(cell$pseudo_seed_id, 10L)))) > 1e-12) stop("Pinned density seed is not reproducible.")
  objective <- function(log_nu) mean(lg - log_dens(U, rep(1L, d), exp(log_nu), null_sigma, seed_of(cell$pseudo_seed_id, 11L)))
  fit <- stats::optimize(objective, log(c(1.5, 15)), tol = .002)
  extended <- FALSE
  if (exp(fit$minimum) >= 14.9) { fit <- stats::optimize(objective, log(c(1.5, 60)), tol = .002); extended <- TRUE }
  nu <- exp(fit$minimum); step <- log(1.25)
  gap <- min(abs(vapply(c(-step, step), function(z) objective(log(nu) + z), numeric(1)) - fit$objective))
  lg2 <- log_dens(U, S0, c(cell$nu1, cell$nu2), gtc_sigma, seed_of(cell$pseudo_seed_id, 12L))
  lt1 <- log_dens(U, rep(1L, d), nu, null_sigma, seed_of(cell$pseudo_seed_id, 11L))
  lt2 <- log_dens(U, rep(1L, d), nu, null_sigma, seed_of(cell$pseudo_seed_id, 13L))
  list(label = label, nu = nu, kl = fit$objective, runtime_sec = as.numeric(Sys.time() - t0, units = "secs"),
       density_noise = mean(abs((lg - lt1) - (lg2 - lt2))), kl_neighbour_gap = gap, upper_bound_extended = extended)
}

family_path <- function(family_id) file.path(out_root, "families", sprintf("family_%02d.rds", family_id))
qc_ratio <- function(x) {
  if (!is.finite(x$density_noise) || !is.finite(x$kl_neighbour_gap) || x$kl_neighbour_gap <= 0) return(Inf)
  x$density_noise / x$kl_neighbour_gap
}
classify_family_qc <- function(o1, o2) {
  ratio <- max(qc_ratio(o1), qc_ratio(o2))
  status <- if (ratio < qc_default_threshold) "completed_qc_01" else if (ratio < qc_relaxed_threshold) "completed_qc_02" else "failed_qc"
  list(status = status, max_ratio = ratio,
       threshold_used = if (status == "completed_qc_01") qc_default_threshold else if (status == "completed_qc_02") qc_relaxed_threshold else NA_real_)
}
prepare_family <- function(cell) {
  path <- family_path(cell$family_id)
  if (file.exists(path)) {
    ans <- readRDS(path)
    if (is.null(ans$status) && !is.null(ans$o1) && !is.null(ans$o2)) {
      gate <- classify_family_qc(ans$o1, ans$o2)
      ans$status <- gate$status; ans$max_noise_gap_ratio <- gate$max_ratio; ans$qc_threshold_used <- gate$threshold_used
    }
    if (is.null(ans$status)) stop("Family checkpoint has no valid status: ", path, call. = FALSE)
    write_state("families", sprintf("family_%02d", cell$family_id), ans$status,
      "Validated existing family checkpoint", family_id = cell$family_id,
      qc_threshold = ans$qc_threshold_used, noise_gap_ratio = ans$max_noise_gap_ratio, path = path)
    return(ans)
  }
  t0 <- Sys.time(); Sigma_true <- make_equicorr(cell$rho)
  log_msg("family %d: estimating pseudo-true parameters (checkpoint %s)", cell$family_id, path)
  set.seed(seed_of(cell$pseudo_seed_id, 1L)); U_kl <- gen_gtc(L_KL, Sigma_true, cell$nu1, cell$nu2)
  Sigma_tau <- tau_scale(U_kl)
  o1 <- one_dim_pseudotrue(U_kl, Sigma_true, Sigma_true, cell, "O1_fixed")
  o2 <- one_dim_pseudotrue(U_kl, Sigma_tau, Sigma_tau, cell, "O2_tau")
  gate <- classify_family_qc(o1, o2)
  if (gate$status == "failed_qc") {
    ans <- list(status = gate$status, max_noise_gap_ratio = gate$max_ratio, qc_threshold_used = NA_real_,
      Sigma_true = Sigma_true, Sigma_tau = Sigma_tau, o1 = o1, o2 = o2,
      elapsed_sec = as.numeric(Sys.time() - t0, units = "secs"))
    atomic_save_rds(ans, path)
    write_state("families", sprintf("family_%02d", cell$family_id), "failed_qc",
      sprintf("max density-noise/KL-gap ratio %.6g is not below relaxed threshold %.2f", gate$max_ratio, qc_relaxed_threshold),
      family_id = cell$family_id, qc_threshold = qc_relaxed_threshold,
      noise_gap_ratio = gate$max_ratio, path = path)
    log_msg("family %d FAILED_QC: max noise/gap=%.6g (strict=%.2f, relaxed=%.2f); diagnostic checkpoint -> %s",
      cell$family_id, gate$max_ratio, qc_default_threshold, qc_relaxed_threshold, path)
    return(ans)
  }
  if (gate$status == "completed_qc_02") {
    log_msg("family %d QC RELAXED: max noise/gap=%.6g missed strict %.2f but passed fallback %.2f",
      cell$family_id, gate$max_ratio, qc_default_threshold, qc_relaxed_threshold)
  }
  set.seed(seed_of(cell$pseudo_seed_id, 2L)); U0 <- gen_t(L_KL, Sigma_tau, o2$nu)
  ans <- list(status = gate$status, max_noise_gap_ratio = gate$max_ratio,
              qc_threshold_used = gate$threshold_used, Sigma_true = Sigma_true, Sigma_tau = Sigma_tau, o1 = o1, o2 = o2,
              count_p1 = lapply(q_values, function(q) count_probabilities(U_kl, q)),
              count_p0 = lapply(q_values, function(q) count_probabilities(U0, q)),
              elapsed_sec = as.numeric(Sys.time() - t0, units = "secs"))
  atomic_save_rds(ans, path)
  write_state("families", sprintf("family_%02d", cell$family_id), gate$status,
    if (gate$status == "completed_qc_02") "Relaxed QC threshold used; review required" else "Strict QC threshold passed",
    family_id = cell$family_id, qc_threshold = gate$threshold_used,
    noise_gap_ratio = gate$max_ratio, path = path)
  log_msg("family %d: checkpoint written in %.1f sec -> %s", cell$family_id, ans$elapsed_sec, path)
  ans
}

raw_columns <- c("nu1", "nu2", "rho", "N", "hypothesis", "replicate", "seed", "statistic", "q", "score", "sparse_bin_rate", "threshold_version", "reject", "runtime_sec", "software", "nvmix_version")
raw_rows <- function(cell, hypothesis, rep, seed, U, family) {
  t0 <- Sys.time(); c02 <- c02_scores(U)
  l1 <- sum(log_dens(U, S0, c(cell$nu1, cell$nu2), family$Sigma_true, seed_of(cell$id, 30L)) -
              log_dens(U, rep(1L, d), family$o1$nu, family$Sigma_true, seed_of(cell$id, 31L)))
  l2 <- sum(log_dens(U, S0, c(cell$nu1, cell$nu2), family$Sigma_tau, seed_of(cell$id, 32L)) -
              log_dens(U, rep(1L, d), family$o2$nu, family$Sigma_tau, seed_of(cell$id, 33L)))
  o3 <- count_scores(U, family$count_p1, family$count_p0)
  elapsed <- as.numeric(Sys.time() - t0, units = "secs")
  common <- data.frame(nu1 = cell$nu1, nu2 = cell$nu2, rho = cell$rho, N = cell$N,
                       hypothesis = hypothesis, replicate = rep, seed = seed,
                       threshold_version = "independent_null_q95_M0", reject = NA,
                       software = paste0("R-", getRversion()), nvmix_version = as.character(utils::packageVersion("nvmix")))
  rbind(
    cbind(common, statistic = "T_chi2_C02", q = .60, score = c02$chi2, sparse_bin_rate = c02$sparse, runtime_sec = elapsed),
    cbind(common, statistic = "T_between_C02", q = .60, score = c02$between, sparse_bin_rate = c02$sparse, runtime_sec = 0),
    cbind(common, statistic = "O1_fixed", q = NA_real_, score = l1, sparse_bin_rate = NA_real_, runtime_sec = 0),
    cbind(common, statistic = "O2_tau", q = NA_real_, score = l2, sparse_bin_rate = NA_real_, runtime_sec = 0),
    do.call(rbind, lapply(seq_along(q_values), function(i) cbind(common, statistic = "O3_count_pseudo_lr", q = q_values[[i]], score = o3$score[[i]], sparse_bin_rate = o3$sparse[[i]], runtime_sec = 0)))
  )[, raw_columns]
}

hypotheses_for <- function() list(
  H0_tau_calibration = list(R = M0, stream = 40L, type = "tau"),
  H0_tau_validation = list(R = R0, stream = 50L, type = "tau"),
  H0_O1_calibration = list(R = M0, stream = 70L, type = "o1"),
  H0_O1_validation = list(R = R0, stream = 80L, type = "o1"),
  H1 = list(R = R1, stream = 60L, type = "h1")
)
chunk_path <- function(cell, hypothesis, chunk_id) file.path(out_root, "chunks", sprintf("cell_%02d", cell$id), sprintf("%s_chunk_%04d.csv", hypothesis, chunk_id))
chunk_ok <- function(path, expected_rows, quarantine = TRUE) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = identity)
  valid <- !inherits(x, "error") && identical(names(x), raw_columns) &&
    nrow(x) == expected_rows && all(is.finite(x$score))
  if (!valid) {
    if (quarantine) {
      bad <- paste0(path, ".invalid-", format(Sys.time(), "%Y%m%dT%H%M%S"))
      if (!file.rename(path, bad)) unlink(path)
      log_msg("INVALID chunk checkpoint quarantined: %s", bad)
    }
    return(FALSE)
  }
  TRUE
}
make_chunk_jobs <- function(cell) {
  jobs <- list(); h <- hypotheses_for()
  for (name in names(h)) {
    reps <- seq_len(h[[name]]$R)
    groups <- split(reps, ceiling(seq_along(reps) / chunk_size))
    for (k in seq_along(groups)) jobs[[length(jobs) + 1L]] <- list(cell = cell, hypothesis = name, spec = h[[name]], reps = groups[[k]], chunk_id = k)
  }
  jobs
}
run_chunk <- function(job, family) {
  path <- chunk_path(job$cell, job$hypothesis, job$chunk_id)
  expected_rows <- length(job$reps) * 8L
  if (chunk_ok(path, expected_rows)) return(list(path = path, skipped = TRUE, n = length(job$reps), elapsed = 0))
  t0 <- Sys.time(); rows <- vector("list", length(job$reps))
  for (i in seq_along(job$reps)) {
    r <- job$reps[[i]]; seed <- seed_of(job$cell$id, job$spec$stream, r); set.seed(seed)
    U <- switch(job$spec$type,
      tau = gen_t(job$cell$N, family$Sigma_tau, family$o2$nu),
      o1 = gen_t(job$cell$N, family$Sigma_true, family$o1$nu),
      h1 = gen_gtc(job$cell$N, family$Sigma_true, job$cell$nu1, job$cell$nu2)
    )
    rows[[i]] <- raw_rows(job$cell, job$hypothesis, r, seed, U, family)
  }
  atomic_write_csv(do.call(rbind, rows), path)
  list(path = path, skipped = FALSE, n = length(job$reps), elapsed = as.numeric(Sys.time() - t0, units = "secs"))
}
run_chunk_safe <- function(job, family) {
  tryCatch({
    ans <- run_chunk(job, family)
    ans$status <- family$status
    ans$job <- job
    ans
  }, error = function(e) list(status = "failed_operational", error = conditionMessage(e), job = job,
    path = chunk_path(job$cell, job$hypothesis, job$chunk_id), n = length(job$reps), elapsed = NA_real_))
}

cell_raw <- function(cell) {
  jobs <- make_chunk_jobs(cell)
  paths <- vapply(jobs, function(job) chunk_path(cell, job$hypothesis, job$chunk_id), character(1))
  expected <- vapply(jobs, function(job) length(job$reps) * 8L, integer(1))
  valid <- mapply(chunk_ok, paths, expected, MoreArgs = list(quarantine = TRUE))
  if (!all(valid)) return(NULL)
  raw <- do.call(rbind, lapply(paths, utils::read.csv, stringsAsFactors = FALSE))
  specs <- hypotheses_for()
  expected_reps <- vapply(specs, function(x) x$R, integer(1))
  actual_reps <- vapply(names(specs), function(name) length(unique(raw$replicate[raw$hypothesis == name])), integer(1))
  if (!identical(unname(actual_reps), unname(expected_reps))) return(NULL)
  raw
}
summarise_stat <- function(raw, cell, statistic, q, role, stable, cal_hyp, val_hyp) {
  q_ok <- if (is.na(q)) is.na(raw$q) else !is.na(raw$q) & raw$q == q
  x <- raw[raw$statistic == statistic & q_ok, ]
  cal <- x$score[x$hypothesis == cal_hyp]; val <- x$score[x$hypothesis == val_hyp]; alt <- x$score[x$hypothesis == "H1"]
  do.call(rbind, lapply(alphas, function(alpha) {
    threshold <- unname(stats::quantile(cal, 1 - alpha, names = FALSE, type = 8)); s <- sum(val > threshold); p <- sum(alt > threshold)
    si <- ci_exact(s, length(val)); pi <- ci_exact(p, length(alt))
    data.frame(statistic = statistic, q = q, o3_role = role,
      sparse_bin_rate = mean(x$sparse_bin_rate[x$hypothesis == val_hyp], na.rm = TRUE), threshold_stable = stable,
      nu1 = cell$nu1, nu2 = cell$nu2, rho = cell$rho, N = cell$N, alpha = alpha, threshold = threshold,
      size = s / length(val), size_lwr = si[[1]], size_upr = si[[2]], power = p / length(alt), power_lwr = pi[[1]], power_upr = pi[[2]],
      auc = auc_of(alt, cal), runtime_sec = sum(x$runtime_sec), stringsAsFactors = FALSE)
  }))
}
cell_summary_path <- function(cell) file.path(out_root, "cell_summaries", sprintf("cell_%02d.csv", cell$id))
summarise_cell <- function(cell) {
  path <- cell_summary_path(cell)
  raw <- cell_raw(cell)
  if (is.null(raw)) return(NULL)
  if (file.exists(path)) return(path)
  out <- list()
  for (stat in c("O1_fixed", "O2_tau", "T_chi2_C02", "T_between_C02", "O3_count_pseudo_lr")) {
    qs <- if (stat == "O3_count_pseudo_lr") q_values else if (stat %in% c("T_chi2_C02", "T_between_C02")) .60 else NA_real_
    prefix <- if (stat == "O1_fixed") "H0_O1" else "H0_tau"
    for (q in qs) {
      role <- NA_character_; stable <- TRUE
      if (stat == "O3_count_pseudo_lr") {
        cal <- raw$score[raw$statistic == stat & raw$q == q & raw$hypothesis == "H0_tau_calibration"]
        half <- floor(length(cal) / 2); a <- stats::quantile(cal[seq_len(half)], .95, names = FALSE, type = 8); b <- stats::quantile(cal[(half + 1):length(cal)], .95, names = FALSE, type = 8)
        stable <- is.finite(a) && is.finite(b) && abs(a - b) / max(1, abs(mean(c(a, b)))) <= .15
        sparse <- mean(raw$sparse_bin_rate[raw$statistic == stat & raw$q == q & raw$hypothesis == "H0_tau_validation"])
        role <- if (q == .60) "frozen_primary" else if (q %in% c(.75, .80)) "formal_secondary" else if (stable && sparse < .10) "formal_secondary" else "diagnostic_extreme"
      }
      out[[length(out) + 1L]] <- summarise_stat(raw, cell, stat, q, role, stable, paste0(prefix, "_calibration"), paste0(prefix, "_validation"))
    }
  }
  atomic_write_csv(do.call(rbind, out), path)
  path
}

write_family_outputs <- function() {
  ids <- cells[!duplicated(vapply(cells, function(x) x$family_id, integer(1)))]
  entries <- lapply(ids, function(id) {
    path <- family_path(id$family_id)
    if (!file.exists(path)) return(NULL)
    value <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(value) && is.null(value$status) && !is.null(value$o1) && !is.null(value$o2)) {
      gate <- classify_family_qc(value$o1, value$o2)
      value$status <- gate$status; value$max_noise_gap_ratio <- gate$max_ratio; value$qc_threshold_used <- gate$threshold_used
    }
    list(id = id, value = value)
  })
  entries <- Filter(function(x) !is.null(x) && !is.null(x$value) && !is.null(x$value$o1) && !is.null(x$value$o2), entries)
  param_rows <- unlist(lapply(entries, function(e) {
    if (!e$value$status %in% c("completed_qc_01", "completed_qc_02")) return(NULL)
    lapply(list(e$value$o1, e$value$o2), function(y) data.frame(comparison = y$label, nu1 = e$id$nu1, nu2 = e$id$nu2, rho = e$id$rho, nu_hat = y$nu, kl = y$kl, runtime_sec = y$runtime_sec, qc_status = e$value$status))
  }), recursive = FALSE)
  params <- if (length(param_rows)) do.call(rbind, param_rows) else NULL
  qc_rows <- unlist(lapply(entries, function(e) lapply(list(e$value$o1, e$value$o2), function(y)
    data.frame(comparison = y$label, family_id = e$id$family_id, nu1 = e$id$nu1, nu2 = e$id$nu2, rho = e$id$rho,
      density_noise = y$density_noise, kl_neighbour_gap = y$kl_neighbour_gap,
      noise_gap_ratio = qc_ratio(y), qc_status = e$value$status,
      qc_default_threshold = qc_default_threshold, qc_relaxed_threshold = qc_relaxed_threshold,
      qc_threshold_used = e$value$qc_threshold_used))), recursive = FALSE)
  qc <- do.call(rbind, qc_rows)
  details <- do.call(rbind, unlist(lapply(entries, function(e) lapply(list(e$value$o1, e$value$o2), function(y)
    data.frame(comparison = y$label, family_id = e$id$family_id, nu1 = e$id$nu1, nu2 = e$id$nu2, rho = e$id$rho,
      upper_bound_extended = y$upper_bound_extended, density_noise = y$density_noise,
      kl_neighbour_gap = y$kl_neighbour_gap, noise_gap_ratio = qc_ratio(y), qc_status = e$value$status))), recursive = FALSE))
  completed <- Filter(function(e) e$value$status %in% c("completed_qc_01", "completed_qc_02"), entries)
  scales <- do.call(rbind, lapply(completed, function(e) { ij <- expand.grid(i = seq_len(d), j = seq_len(d)); data.frame(comparison = "O2_tau", nu1 = e$id$nu1, nu2 = e$id$nu2, rho = e$id$rho, parameter = "Sigma_tau", i = ij$i, j = ij$j, value = as.vector(e$value$Sigma_tau), qc_status = e$value$status) }))
  final <- file.path(out_root, "final"); dir.create(final, recursive = TRUE, showWarnings = FALSE)
  if (!is.null(params)) atomic_write_csv(params, file.path(final, "oracle_pseudotrue_parameters.csv"))
  if (!is.null(qc)) atomic_write_csv(qc, file.path(final, "oracle_numerical_qc.csv"))
  if (!is.null(details)) atomic_write_csv(details, file.path(final, "oracle_numerical_qc_details.csv"))
  if (!is.null(scales)) atomic_write_csv(scales, file.path(final, "oracle_pseudotrue_scale_details.csv"))
}
merge_raw <- function(paths, target) {
  tmp <- tempfile(".tmp-", dirname(target), fileext = ".csv"); on.exit(unlink(tmp), add = TRUE)
  con <- file(tmp, open = "wt")
  for (i in seq_along(paths)) {
    lines <- readLines(paths[[i]], warn = FALSE)
    writeLines(if (i == 1L) lines else lines[-1], con, useBytes = TRUE)
  }
  close(con)
  if (!file.rename(tmp, target)) stop("Atomic rename failed: ", target, call. = FALSE)
}
finalize <- function() {
  summary_paths <- vapply(cells, cell_summary_path, character(1))
  final <- file.path(out_root, "final"); dir.create(final, recursive = TRUE, showWarnings = FALSE)
  summary_paths <- summary_paths[file.exists(summary_paths)]
  if (length(summary_paths)) atomic_write_csv(do.call(rbind, lapply(summary_paths, utils::read.csv, stringsAsFactors = FALSE)), file.path(final, "oracle_ceilings.csv"))
  completed_cells <- cells[vapply(cells, function(cell) file.exists(cell_summary_path(cell)), logical(1))]
  chunk_paths <- unlist(lapply(completed_cells, function(cell) list.files(file.path(out_root, "chunks", sprintf("cell_%02d", cell$id)), full.names = TRUE, pattern = "\\.csv$")))
  if (length(chunk_paths)) merge_raw(sort(chunk_paths), file.path(final, "oracle_raw_scores.csv"))
  write_family_outputs()
  states <- collect_states()
  atomic_write_csv(states, file.path(final, "oracle_run_states.csv"))
  complete <- nrow(states) > 0L && all(states$status[states$scope == "cells"] %in% c("completed_qc_01", "completed_qc_02")) &&
    sum(states$scope == "cells") == length(cells)
  atomic_write_csv(data.frame(stage = "O1", complete = complete, expected_cells = length(cells),
    completed_cells = length(summary_paths), failed_qc_families = sum(states$scope == "families" & states$status == "failed_qc"),
    failed_operational = sum(states$status == "failed_operational")), file.path(final, "oracle_stage_status.csv"))
  log_msg("FINALIZE: durable partial/complete O1 outputs written (complete=%s) -> %s", complete, final)
  complete
}

if (mode == "merge") {
  finalize()
  quit(status = 0)
}

manifest_cells <- lapply(cells, function(x) x[setdiff(names(x), "pseudo_seed_id")])
manifest <- list(mode = mode, L_KL = L_KL, M0 = M0, R0 = R0, R1 = R1, chunk_size = chunk_size,
                 qc_default_threshold = qc_default_threshold, qc_relaxed_threshold = qc_relaxed_threshold,
                 density_control = density_control, cells = manifest_cells)
manifest_path <- file.path(out_root, "manifest.rds")
if (file.exists(manifest_path)) {
  old <- readRDS(manifest_path)
  if (is.null(old$qc_default_threshold)) old$qc_default_threshold <- qc_default_threshold
  if (is.null(old$qc_relaxed_threshold)) old$qc_relaxed_threshold <- qc_relaxed_threshold
  old <- old[names(manifest)]
  if (!identical(old, manifest)) stop("Existing checkpoint root has a different configuration: ", out_root, call. = FALSE)
} else atomic_save_rds(manifest, manifest_path)

log_msg("=== O1 parallel mode=%s cells=%d cores=%d chunk=%d checkpoint_root=%s ===", mode, length(cells), cores, chunk_size, out_root)
for (i in seq_along(cells)) {
  cell <- cells[[i]]; cell_t0 <- Sys.time()
  family <- tryCatch(prepare_family(cell), error = function(e) {
    write_state("families", sprintf("family_%02d", cell$family_id), "failed_operational", conditionMessage(e), family_id = cell$family_id)
    log_msg("family %d FAILED_OPERATIONAL: %s", cell$family_id, conditionMessage(e))
    list(status = "failed_operational", error = conditionMessage(e))
  })
  if (family$status %in% c("failed_qc", "failed_operational")) {
    write_state("cells", sprintf("cell_%02d", cell$id), "skipped_dependency",
      sprintf("family %d status is %s", cell$family_id, family$status), family_id = cell$family_id, cell_id = cell$id)
    for (job in make_chunk_jobs(cell)) write_state("chunks",
      sprintf("cell_%02d_%s_%04d", cell$id, job$hypothesis, job$chunk_id), "skipped_dependency",
      sprintf("family %d status is %s", cell$family_id, family$status), family_id = cell$family_id,
      cell_id = cell$id, hypothesis = job$hypothesis, chunk_id = job$chunk_id,
      path = chunk_path(cell, job$hypothesis, job$chunk_id))
    log_msg("cell %d/%d SKIPPED_DEPENDENCY: family %d status=%s", i, length(cells), cell$family_id, family$status)
    next
  }
  jobs <- make_chunk_jobs(cell)
  durable <- vapply(jobs, function(job) chunk_ok(chunk_path(job$cell, job$hypothesis, job$chunk_id), length(job$reps) * 8L), logical(1))
  for (job in jobs[durable]) {
    write_state("chunks", sprintf("cell_%02d_%s_%04d", cell$id, job$hypothesis, job$chunk_id), family$status,
      "Validated existing checkpoint", family_id = cell$family_id, cell_id = cell$id,
      hypothesis = job$hypothesis, chunk_id = job$chunk_id, qc_threshold = family$qc_threshold_used,
      noise_gap_ratio = family$max_noise_gap_ratio, path = chunk_path(cell, job$hypothesis, job$chunk_id))
  }
  pending <- jobs[!durable]
  log_msg("cell %d/%d (nu=%g,%g rho=%.2f N=%d): %d/%d chunks already durable", i, length(cells), cell$nu1, cell$nu2, cell$rho, cell$N, length(jobs) - length(pending), length(jobs))
  if (length(pending)) {
    waves <- split(pending, ceiling(seq_along(pending) / cores)); complete <- length(jobs) - length(pending)
    for (wave in waves) {
      got <- parallel::mclapply(wave, run_chunk_safe, family = family, mc.cores = min(cores, length(wave)), mc.preschedule = FALSE)
      for (result_index in seq_along(got)) {
        x <- got[[result_index]]
        if (inherits(x, "try-error") || !is.list(x)) {
          job <- wave[[result_index]]
          x <- list(status = "failed_operational", error = as.character(x), job = job,
            path = chunk_path(job$cell, job$hypothesis, job$chunk_id), n = length(job$reps), elapsed = NA_real_)
        }
        job <- x$job
        state_id <- sprintf("cell_%02d_%s_%04d", cell$id, job$hypothesis, job$chunk_id)
        if (identical(x$status, "failed_operational")) {
          write_state("chunks", state_id, "failed_operational", x$error, family_id = cell$family_id,
            cell_id = cell$id, hypothesis = job$hypothesis, chunk_id = job$chunk_id, path = x$path)
          log_msg("  chunk FAILED_OPERATIONAL: %s: %s", x$path, x$error)
        } else {
          complete <- complete + 1L
          write_state("chunks", state_id, family$status, if (x$skipped) "Validated existing checkpoint" else "Checkpoint written",
            family_id = cell$family_id, cell_id = cell$id, hypothesis = job$hypothesis, chunk_id = job$chunk_id,
            qc_threshold = family$qc_threshold_used, noise_gap_ratio = family$max_noise_gap_ratio, path = x$path)
          log_msg("  checkpoint %d/%d (%d reps, %.1fs): %s", complete, length(jobs), x$n, x$elapsed, x$path)
        }
      }
    }
  }
  summary_path <- tryCatch(summarise_cell(cell), error = function(e) {
    log_msg("cell %d summary FAILED_OPERATIONAL: %s", cell$id, conditionMessage(e)); NULL
  })
  if (is.null(summary_path)) {
    write_state("cells", sprintf("cell_%02d", cell$id), "failed_operational", "One or more expected chunks are missing or invalid",
      family_id = cell$family_id, cell_id = cell$id, qc_threshold = family$qc_threshold_used,
      noise_gap_ratio = family$max_noise_gap_ratio)
    log_msg("cell %d/%d INCOMPLETE; later cells will continue", i, length(cells))
  } else {
    write_state("cells", sprintf("cell_%02d", cell$id), family$status,
      if (family$status == "completed_qc_02") "Completed using relaxed family QC threshold" else "Completed using strict family QC threshold",
      family_id = cell$family_id, cell_id = cell$id, qc_threshold = family$qc_threshold_used,
      noise_gap_ratio = family$max_noise_gap_ratio, path = summary_path)
    log_msg("cell %d/%d COMPLETE status=%s in %.1f sec; summary checkpoint: %s", i, length(cells), family$status,
      as.numeric(Sys.time() - cell_t0, units = "secs"), summary_path)
  }
}
finalize()
log_msg("DONE mode=%s", mode)
