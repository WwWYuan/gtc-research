# Plotting ONLY. Reads the existing smoke CSVs (no new simulation) and writes
# two PDFs into results/. Also recomputes AUC + error rates for ALL statistics
# (the original run's evaluation loop skipped T_chi2/T_zmax/T_zcount because
# they were left out of the `stat_cols` vector -- fixed here).

root <- "scripts/chapter4/v4_GTCScreening"
df <- read.csv(file.path(root, "results/smoke_detection_raw.csv"), check.names = FALSE)

stat_cols <- c("T_sum", "T_chi2", "T_zcount", "T_count", "T_ellsd",
               "T_max", "T_ellmax", "T_zmax", "B_tausd")
N_values <- sort(unique(df$N))

auc <- function(pos, neg) {
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))
}
best_worst_error <- function(pos, neg) {
  cand <- sort(unique(c(pos, neg)))
  mids <- (head(cand, -1) + tail(cand, -1)) / 2
  worst <- Inf
  for (thr in mids) {
    typeII <- mean(pos < thr); typeI <- mean(neg >= thr)
    worst <- min(worst, max(typeI, typeII))
  }
  worst
}

# recompute AUC + worst-error for every statistic, per N, per null
auc_tab <- list(); err_tab <- list()
for (N in N_values) {
  pos    <- df[df$N == N & df$generator == "gtc", ]
  t_null <- df[df$N == N & df$generator %in% c("t_nu5", "t_nu8"), ]
  g_null <- df[df$N == N & df$generator == "gaussian", ]
  for (s in stat_cols) {
    auc_tab[[length(auc_tab) + 1]] <- data.frame(
      N = N, stat = s,
      AUC_t = auc(pos[[s]], t_null[[s]]),
      AUC_gauss = auc(pos[[s]], g_null[[s]]))
    err_tab[[length(err_tab) + 1]] <- data.frame(
      N = N, stat = s,
      worst_t = best_worst_error(pos[[s]], t_null[[s]]),
      worst_gauss = best_worst_error(pos[[s]], g_null[[s]]))
  }
}
auc_tab <- do.call(rbind, auc_tab)
err_tab <- do.call(rbind, err_tab)
write.csv(auc_tab, file.path(root, "results/smoke_detection_auc_allstats.csv"), row.names = FALSE)
write.csv(err_tab, file.path(root, "results/smoke_detection_error_allstats.csv"), row.names = FALSE)

# ---------- PDF 1: worst-case error vs N ----------
pdf(file.path(root, "results/error_vs_N.pdf"), width = 8, height = 5.5)
par(mar = c(4.5, 4.5, 3, 1))
xs <- log10(N_values)
plot(NA, xlim = range(xs), ylim = c(0, 0.55), xaxt = "n",
     xlab = "sample size N (log scale)", ylab = "worst of Type I / Type II error",
     main = "Grouped-t screening: worst-case error vs N (oracle threshold)")
axis(1, at = xs, labels = N_values)
abline(h = 0.10, lty = 2, col = "grey50"); text(min(xs), 0.12, "0.10 target", col = "grey40", pos = 4, cex = 0.85)
lines(xs, err_tab$worst_t[err_tab$stat == "T_sum"],  col = "#2a78d6", lwd = 2, type = "b", pch = 16)
lines(xs, err_tab$worst_t[err_tab$stat == "T_chi2"], col = "#4a3aa7", lwd = 2, type = "b", pch = 17, lty = 1)
lines(xs, err_tab$worst_gauss[err_tab$stat == "T_sum"], col = "#1baf7a", lwd = 2, type = "b", pch = 16, lty = 2)
lines(xs, err_tab$worst_t[err_tab$stat == "B_tausd"], col = "#e34948", lwd = 2, type = "b", pch = 4)
legend("topright", bty = "n", lwd = 2,
       col = c("#2a78d6", "#4a3aa7", "#1baf7a", "#e34948"),
       pch = c(16, 17, 16, 4), lty = c(1, 1, 2, 1),
       legend = c("T_sum: gtc vs t (hard case)", "T_chi2: gtc vs t",
                  "T_sum: gtc vs Gaussian", "correlation baseline: gtc vs t"))
dev.off()

# ---------- PDF 2: AUC vs N, one panel per null ----------
pdf(file.path(root, "results/auc_vs_N.pdf"), width = 10, height = 5.5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
show_stats <- c("T_sum", "T_chi2", "T_count", "T_ellsd", "T_max", "B_tausd")
cols <- c("#2a78d6", "#4a3aa7", "#1baf7a", "#eda100", "#e87ba4", "#e34948")
for (nullname in c("AUC_t", "AUC_gauss")) {
  ttl <- if (nullname == "AUC_t") "gtc vs ordinary-t (hard case)" else "gtc vs Gaussian"
  plot(NA, xlim = range(xs), ylim = c(0.5, 1.0), xaxt = "n",
       xlab = "sample size N (log scale)", ylab = "AUC (gtc = positive)", main = ttl)
  axis(1, at = xs, labels = N_values); abline(h = c(0.9, 0.95), lty = 3, col = "grey70")
  for (i in seq_along(show_stats)) {
    lines(xs, auc_tab[[nullname]][auc_tab$stat == show_stats[i]],
          col = cols[i], lwd = 2, type = "b", pch = 16)
  }
  legend("bottomright", bty = "n", lwd = 2, col = cols, pch = 16, legend = show_stats, cex = 0.9)
}
dev.off()

cat("wrote:\n  results/error_vs_N.pdf\n  results/auc_vs_N.pdf\n",
    "  results/smoke_detection_auc_allstats.csv\n  results/smoke_detection_error_allstats.csv\n")
cat("\n=== AUC (all statistics) ===\n"); print(auc_tab, row.names = FALSE, digits = 3)
