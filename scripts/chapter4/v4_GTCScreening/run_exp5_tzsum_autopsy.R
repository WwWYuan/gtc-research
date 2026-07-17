# Experiment 5: pair-level autopsy of T_zsum vs T_chi2 (report "Next steps" #1).
# Question: did bootstrap studentization fail because it (a) shrinks true
# signal pairs (SE inflation / bias shrinkage), (b) raises the null threshold,
# or (c) the underlying ell signal is simply too weak (signal-limited /
# pair dilution)?
#
# Matched H0/H1: alt_reference (nu0 = 2,5,8,15; S0 = 1,1,2,2,3,3,4,4,4),
# equicorrelation rho = 0.7, N in {200, 500}; matched null = ordinary-t with
# nu = round(mean(nu0)) = 8. R = 100 per hypothesis, B = 200.
# Persists per-dataset-per-pair bootstrap SUMMARIES (mean/sd), never the raw
# bootstrap arrays (Experiment-1 contract rule).
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp5_tzsum_autopsy.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp5_tzsum_autopsy.R full

suppressPackageStartupMessages({
  library(nvmix)
  library(parallel)
})

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)
source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "smoke"
stopifnot(mode %in% c("smoke", "full"))

out_dir <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(log_dir, sprintf("exp5_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
  flush(log_con)
}
res_path <- function(name) {
  if (mode == "smoke") name <- sub("\\.csv$", "_smoke.csv", name)
  file.path(out_dir, name)
}

d <- 9L
q <- 0.6
a_smooth <- 0.5
S0 <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
nu0 <- c(2, 5, 8, 15)
rho <- 0.7
nu_null <- round(mean(nu0))  # 8
B <- 200L
BASE <- 20260709L
N_values <- c(200L, 500L)
R <- if (mode == "smoke") 10L else 100L
n_cores <- max(1L, as.integer(Sys.getenv("GTC_EXP5_CORES", unset = as.character(max(1, parallel::detectCores() - 1L)))))

make_equicorr <- function(d, rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
Sigma <- make_equicorr(d, rho)
gen_gtc <- function(N) nvmix::rgStudentcopula(N, groupings = S0, df = nu0, scale = Sigma)
gen_null_t <- function(N) nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu_null, scale = Sigma)

# pair bookkeeping (positions -> true H1 group labels; H0 pairs are labelled
# by the same positions so pair classes are matched across hypotheses)
pairs <- utils::combn(d, 2)
np <- ncol(pairs)
pair_meta <- data.frame(
  pair_id = seq_len(np),
  i = pairs[1, ], j = pairs[2, ],
  group_i = S0[pairs[1, ]], group_j = S0[pairs[2, ]]
)
pair_meta$pair_type <- ifelse(pair_meta$group_i == pair_meta$group_j, "within", "between")
pair_meta$df_pair <- mapply(function(gi, gj) paste(sort(c(nu0[gi], nu0[gj])), collapse = "-"),
                            pair_meta$group_i, pair_meta$group_j)

# Per-dataset pair-level quantities: original counts / ell / se / z, plus
# bootstrap summaries (mean, sd, bias) with region fixed from the original
# sample's Kendall-tau sign, shared idx across pairs (same as gtc_T_zsum).
pairwise_autopsy <- function(U) {
  n <- nrow(U)
  idx <- matrix(sample.int(n, n * B, replace = TRUE), n, B)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho_m <- sin(pi * tau / 2)
  out <- vector("list", np)
  for (k in seq_len(np)) {
    i <- pairs[1, k]; j <- pairs[2, k]
    region <- if (is.finite(rho_m[i, j]) && rho_m[i, j] < 0) "nwse_new" else "folded"
    cnt <- gtc_pair_counts(U[, i], U[, j], q = q, region = region)
    ell0 <- gtc_safe_log_ratio(cnt["A"], cnt["B"], a = a_smooth)
    se0  <- gtc_safe_se(cnt["A"], cnt["B"], a = a_smooth)
    cb <- if (region == "folded") {
      folded_pair_counts_boot(U[, i], U[, j], q, idx)
    } else {
      nwse_new_pair_counts_boot(U[, i], U[, j], q, idx)
    }
    ell_b <- gtc_safe_log_ratio(cb$A, cb$B, a = a_smooth)
    m_b <- mean(ell_b); s_b <- stats::sd(ell_b)
    out[[k]] <- c(A = unname(cnt["A"]), B = unname(cnt["B"]),
                  ell_original = unname(ell0), analytic_se = unname(se0),
                  z_chi2 = unname(ell0 / se0),
                  ell_boot_mean = m_b, ell_boot_sd = s_b,
                  ell_boot_bias = m_b - unname(ell0),
                  z_boot = if (s_b > 0) m_b / s_b else 0)
  }
  do.call(rbind, out)
}

cells <- list()
for (N in N_values) cells[[length(cells) + 1]] <- list(c = length(cells) + 1L, N = N)

log_msg("Mode=%s: N in {%s}, R=%d/hypothesis, B=%d, cores=%d",
        mode, paste(N_values, collapse = ","), R, B, n_cores)

t0 <- Sys.time()
all_rows <- mclapply(cells, function(cl) {
  rows <- list()
  for (hyp in c("H1", "H0")) {
    offset <- if (hyp == "H1") 0L else 50000L
    for (r in seq_len(R)) {
      set.seed(BASE + 40000000L + cl$c * 100000L + offset + r)
      U <- if (hyp == "H1") gen_gtc(cl$N) else gen_null_t(cl$N)
      pm <- pairwise_autopsy(U)
      rows[[length(rows) + 1]] <- data.frame(
        N = cl$N, hypothesis = hyp, rep = r, pair_meta, pm)
    }
  }
  do.call(rbind, rows)
}, mc.cores = n_cores, mc.preschedule = FALSE)
log_msg("Simulation done in %.1fs", as.numeric(Sys.time() - t0, units = "secs"))

pairs_df <- do.call(rbind, all_rows)
pairs_df <- gtc_add_region_metadata(pairs_df)
pairs_df$z_chi2_sq <- pairs_df$z_chi2^2
pairs_df$z_boot_sq <- pairs_df$z_boot^2
pairs_df$delta_z_sq <- pairs_df$z_boot_sq - pairs_df$z_chi2_sq
stopifnot(all(is.finite(pairs_df$ell_original)), all(is.finite(pairs_df$z_boot)))
write.csv(pairs_df, res_path("exp5_tzsum_autopsy_pairs.csv"), row.names = FALSE)
log_msg("Wrote %s (%d rows)", res_path("exp5_tzsum_autopsy_pairs.csv"), nrow(pairs_df))

# --- aggregates per dataset --------------------------------------------------
agg <- aggregate(cbind(T_chi2 = z_chi2_sq, T_zsum = z_boot_sq) ~ N + hypothesis + rep,
                 data = pairs_df, FUN = sum)
agg <- gtc_add_region_metadata(agg)
write.csv(agg, res_path("exp5_tzsum_autopsy_aggregate.csv"), row.names = FALSE)
log_msg("Wrote %s (%d rows)", res_path("exp5_tzsum_autopsy_aggregate.csv"), nrow(agg))

# --- analysis (logged; the report recomputes from the CSVs) ------------------
auc_of <- function(x1, x0) {
  rk <- rank(c(x1, x0)); n1 <- length(x1); n0 <- length(x0)
  (sum(rk[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

log_msg("--- Pair-class summary (per N: |ell| levels, SE ratio, pair-level AUC) ---")
for (N in N_values) {
  sub <- pairs_df[pairs_df$N == N, ]
  classes <- unique(sub[, c("pair_type", "df_pair")])
  classes <- classes[order(classes$pair_type, classes$df_pair), ]
  for (ci in seq_len(nrow(classes))) {
    pt <- classes$pair_type[ci]; dfp <- classes$df_pair[ci]
    s1 <- sub[sub$hypothesis == "H1" & sub$pair_type == pt & sub$df_pair == dfp, ]
    s0 <- sub[sub$hypothesis == "H0" & sub$pair_type == pt & sub$df_pair == dfp, ]
    log_msg("  N=%d %-7s df=%-5s: |ell| H1=%.3f H0=%.3f | se_an=%.3f sd_boot=%.3f ratio=%.2f | bias=%.3f | AUC|z| chi2=%.3f boot=%.3f",
            N, pt, dfp,
            mean(abs(s1$ell_original)), mean(abs(s0$ell_original)),
            mean(s1$analytic_se), mean(s1$ell_boot_sd),
            mean(s1$ell_boot_sd / s1$analytic_se),
            mean(abs(s1$ell_boot_mean) - abs(s1$ell_original)),
            auc_of(abs(s1$z_chi2), abs(s0$z_chi2)),
            auc_of(abs(s1$z_boot), abs(s0$z_boot)))
  }
}

log_msg("--- Aggregate separation (diagnostic thresholds = H0 sample q95) ---")
for (N in N_values) {
  a1 <- agg[agg$N == N & agg$hypothesis == "H1", ]
  a0 <- agg[agg$N == N & agg$hypothesis == "H0", ]
  for (s in c("T_chi2", "T_zsum")) {
    thr <- stats::quantile(a0[[s]], 0.95, names = FALSE)
    sep <- (mean(a1[[s]]) - mean(a0[[s]])) / stats::sd(a0[[s]])
    log_msg("  N=%d %-7s: H0 mean=%.1f q95=%.1f | H1 mean=%.1f | std.sep=%.2f | AUC=%.3f | power@q95=%.2f",
            N, s, mean(a0[[s]]), thr, mean(a1[[s]]), sep,
            auc_of(a1[[s]], a0[[s]]), mean(a1[[s]] > thr))
  }
}

close(log_con)
cat("DONE mode=", mode, "\n")
