# Experiment 7: build the CF template library (experiment7_final_statistic_contract.md,
# "CF template library" + gate E7-S0 reconciliation).
#
# For each donor rho in {0.3, 0.7} and pair type in {within_low (2,2),
# within_high (8,8), between (2,8)}, simulate L bivariate draws of the donor
# grouped-t copula, count the folded directional regions at q in {0.60, 0.80}
# (both q from the same draws), and store r1 = A/(A+B) plus
# theta = logit(r1) - logit(1/2).  Orientation: column 1 = low-nu coordinate,
# matching the d=6 combn convention (between pair (i, j) always has i in the
# low-nu group).
#
# Reconciliation gate: the between-pair r1 must match the archived oracle
# count_p1 conditional ratios (o1/families/family_0{1,2}.rds; family_01 =
# rho 0.3, family_02 = rho 0.7; count_p1 list index 1 = q .60, 3 = q .80)
# within 3 * (MC SE) + 1 * (archive row SD across the 9 between rows, which
# reflects Sigma_tau deviation from exact equicorrelation).
#
# Run: Rscript scripts/chapter4/v4_GTCScreening/run_exp7_make_templates.R

suppressPackageStartupMessages(library(nvmix))

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)
exp_dir <- file.path("scripts", "chapter4", "v4_GTCScreening")
source(file.path(exp_dir, "R", "gtc_screening_lib.R"))

BASE <- 20260722L
L_total <- as.integer(Sys.getenv("EXP7_TEMPLATE_L", unset = "2000000"))
batch <- 500000L
q_values <- c(0.60, 0.80)
donor_rhos <- c(0.3, 0.7)
pair_types <- list(
  within_low  = list(groupings = c(1L, 1L), df = 2),
  within_high = list(groupings = c(1L, 1L), df = 8),
  between     = list(groupings = c(1L, 2L), df = c(2, 8))
)

equicorr2 <- function(rho) matrix(c(1, rho, rho, 1), 2, 2)

rows <- list()
for (a in seq_along(donor_rhos)) {
  rho <- donor_rhos[a]
  for (t_idx in seq_along(pair_types)) {
    ptype <- names(pair_types)[t_idx]
    spec <- pair_types[[t_idx]]
    seed <- BASE + 70000000L + t_idx * 100000L + a * 10000L
    set.seed(seed)
    A_tot <- B_tot <- setNames(numeric(length(q_values)), paste0("q", q_values * 100))
    done <- 0L
    while (done < L_total) {
      nb <- min(batch, L_total - done)
      Ub <- nvmix::rgStudentcopula(nb, groupings = spec$groupings, df = spec$df,
                                   scale = equicorr2(rho))
      for (qi in seq_along(q_values)) {
        cnt <- folded_pair_counts(Ub[, 1], Ub[, 2], q = q_values[qi])
        A_tot[qi] <- A_tot[qi] + cnt[["A"]]
        B_tot[qi] <- B_tot[qi] + cnt[["B"]]
      }
      done <- done + nb
    }
    for (qi in seq_along(q_values)) {
      M <- A_tot[qi] + B_tot[qi]
      r1 <- A_tot[qi] / M
      rows[[length(rows) + 1L]] <- data.frame(
        donor_rho = rho, q = q_values[qi], pair_type = ptype,
        L = L_total, tail_count = as.numeric(M),
        r1 = r1, se_r1 = sqrt(r1 * (1 - r1) / M),
        theta = stats::qlogis(r1), seed = seed, stringsAsFactors = FALSE
      )
    }
    cat(sprintf("donor rho=%.1f %s: r1(q60)=%.5f r1(q80)=%.5f\n",
                rho, ptype, A_tot[1] / (A_tot[1] + B_tot[1]), A_tot[2] / (A_tot[2] + B_tot[2])))
  }
}
templates <- do.call(rbind, rows)

## ---- reconciliation against the archived oracle count probabilities ---------
fam_paths <- c(`0.3` = file.path(exp_dir, "oracle_azure_results_20260713", "o1", "families", "family_01.rds"),
               `0.7` = file.path(exp_dir, "oracle_azure_results_20260713", "o1", "families", "family_02.rds"))
q_index <- c(`0.6` = 1L, `0.8` = 3L)
pt <- gtc_pair_types(c(1, 1, 1, 2, 2, 2))

templates$archive_r1_mean <- NA_real_
templates$archive_r1_sd <- NA_real_
templates$reconciled <- NA

for (ri in seq_len(nrow(templates))) {
  fam_path <- fam_paths[[as.character(templates$donor_rho[ri])]]
  if (!file.exists(fam_path)) next
  fam <- readRDS(fam_path)
  # sanity: family rho must match Sigma_true
  stopifnot(abs(fam$Sigma_true[1, 2] - templates$donor_rho[ri]) < 1e-9)
  p1 <- fam$count_p1[[q_index[[as.character(templates$q[ri])]]]]
  r_arch <- p1[, 1] / (p1[, 1] + p1[, 2])
  sel <- switch(templates$pair_type[ri],
                between = pt$between,
                within_low = pt$type == "within_low",
                within_high = pt$type == "within_high")
  templates$archive_r1_mean[ri] <- mean(r_arch[sel])
  templates$archive_r1_sd[ri] <- stats::sd(r_arch[sel])
  tol <- 3 * templates$se_r1[ri] + templates$archive_r1_sd[ri]
  templates$reconciled[ri] <- abs(templates$r1[ri] - templates$archive_r1_mean[ri]) <= tol
}

out_path <- file.path(exp_dir, "results", "exp7_templates.csv")
write.csv(templates, out_path, row.names = FALSE)
cat(sprintf("\nwrote %s (%d rows)\n", out_path, nrow(templates)))
print(templates[, c("donor_rho", "q", "pair_type", "r1", "se_r1", "theta",
                    "archive_r1_mean", "archive_r1_sd", "reconciled")], row.names = FALSE)

if (any(!templates$reconciled, na.rm = TRUE)) {
  cat("\nRECONCILIATION FAILURE: template r1 outside tolerance of archived count_p1\n")
  quit(status = 1L)
}
cat("\nRECONCILIATION PASSED\n")
