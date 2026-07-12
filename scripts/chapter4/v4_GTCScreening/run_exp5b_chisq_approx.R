# Experiment 5b: scaled chi-square approximation of the null distribution
# (report "Next steps" #4, Alternative 1). Pure post-processing of Exp 3
# durable CSVs -- zero new simulation.
#
# T ~ c * chisq(nu_eff) with moments matched to the pivotal null sample:
#   nu_eff = 2 m^2 / v,  c = v / (2 m),  tau_alpha = c * qchisq(1 - alpha, nu_eff).
# Validation: (a) analytic vs empirical tau_alpha per (statistic, N);
# (b) achieved rejection rate of BOTH thresholds on the Stage-1 matched-H0
# datasets (ordinary-t, a member of the composite null), from
# exp3_shootout_raw.csv.
#
# Usage: Rscript scripts/chapter4/v4_GTCScreening/run_exp5b_chisq_approx.R

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)

out_dir <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
null_ref <- read.csv(file.path(out_dir, "exp3_null_reference.csv"), stringsAsFactors = FALSE)
raw <- read.csv(file.path(out_dir, "exp3_shootout_raw.csv"), stringsAsFactors = FALSE)

alphas <- c(0.05, 0.10)
rows <- list()
for (s in unique(null_ref$statistic)) {
  for (N in unique(null_ref$N)) {
    Tn <- null_ref$T[null_ref$statistic == s & null_ref$N == N]
    m <- mean(Tn); v <- var(Tn)
    nu_eff <- 2 * m^2 / v
    c_scale <- v / (2 * m)
    h0 <- raw[raw$hypothesis == "H0" & raw$N == N, s]
    for (al in alphas) {
      tau_emp <- quantile(Tn, 1 - al, names = FALSE)
      tau_chisq <- c_scale * qchisq(1 - al, df = nu_eff)
      rows[[length(rows) + 1]] <- data.frame(
        statistic = s, N = N, M = length(Tn), alpha = al,
        null_mean = m, null_var = v, nu_eff = nu_eff, c_scale = c_scale,
        tau_empirical = tau_emp, tau_chisq = tau_chisq,
        tau_rel_diff = (tau_chisq - tau_emp) / tau_emp,
        reject_H0raw_emp = mean(h0 > tau_emp),
        reject_H0raw_chisq = mean(h0 > tau_chisq),
        n_H0raw = length(h0)
      )
    }
  }
}
res <- do.call(rbind, rows)
out_path <- file.path(out_dir, "exp5b_chisq_approx.csv")
write.csv(res, out_path, row.names = FALSE)
cat("Wrote", out_path, "(", nrow(res), "rows )\n")

cat(sprintf("%-11s %5s %5s | nu_eff %6s c %5s | tau emp/chisq (rel) | rej emp/chisq\n",
            "statistic", "N", "alpha", "", ""))
for (i in seq_len(nrow(res))) {
  r <- res[i, ]
  cat(sprintf("%-11s %5d %5.2f | nu_eff %6.1f c %5.2f | %7.2f /%7.2f (%+5.1f%%) | %.3f / %.3f\n",
              r$statistic, r$N, r$alpha, r$nu_eff, r$c_scale,
              r$tau_empirical, r$tau_chisq, 100 * r$tau_rel_diff,
              r$reject_H0raw_emp, r$reject_H0raw_chisq))
}
