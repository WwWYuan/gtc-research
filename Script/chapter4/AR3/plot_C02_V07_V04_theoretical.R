## Plot theoretical C02_V07_V04 values computed by compute_C02_V07_V04_theoretical.R.

suppressPackageStartupMessages({
  library(plot3D)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
this_file <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else "Script/chapter4/AR3/plot_C02_V07_V04_theoretical.R"
script_dir <- dirname(normalizePath(this_file, mustWork = FALSE))
data_dir <- file.path(script_dir, "data")
plot_dir <- file.path(script_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

data_rds <- file.path(data_dir, "C02_V07_V04_theoretical_grid.rds")
if (!file.exists(data_rds)) {
  stop("Computed data not found. Run compute_C02_V07_V04_theoretical.R first.", call. = FALSE)
}

df <- readRDS(data_rds)
df$rho_round <- round(df$rho, 10)
df$nu1_round <- round(df$nu1, 10)
df$nu2_round <- round(df$nu2, 10)

collapse_duplicates <- function(dat) {
  keys <- paste(dat$rho_round, dat$nu1_round, dat$nu2_round, sep = "|")
  if (!anyDuplicated(keys)) {
    return(dat)
  }
  split_dat <- split(dat, keys)
  out <- do.call(rbind, lapply(split_dat, function(x) {
    x <- x[1, , drop = FALSE]
    x
  }))
  rownames(out) <- NULL
  out
}

df <- collapse_duplicates(df)

png_path <- file.path(plot_dir, "C02_V07_V04_theoretical_four_panel.png")
pdf_path <- file.path(plot_dir, "C02_V07_V04_theoretical_four_panel.pdf")

line_cols <- c("2" = "blue", "5" = "red", "8" = "green3", "15" = "grey65")

surface_matrix <- function(rho_value) {
  sub <- df[df$rho_round == round(rho_value, 10), ]
  nu_vals <- sort(unique(sub$nu1))
  nu2_vals <- sort(unique(sub$nu2))
  if (!setequal(nu_vals, nu2_vals)) {
    stop("Surface grid for rho=", rho_value, " is not square.", call. = FALSE)
  }
  z <- matrix(NA_real_, nrow = length(nu_vals), ncol = length(nu_vals))
  for (i in seq_along(nu_vals)) {
    for (j in seq_along(nu_vals)) {
      val <- sub$distance[sub$nu1_round == round(nu_vals[i], 10) &
                            sub$nu2_round == round(nu_vals[j], 10)]
      if (length(val) == 1L) z[i, j] <- val
    }
  }
  if (anyNA(z)) {
    stop("Surface grid for rho=", rho_value, " has missing values.", call. = FALSE)
  }
  list(nu = nu_vals, z = z)
}

draw_surface <- function(rho_value, label) {
  surf <- surface_matrix(rho_value)
  persp3D(
    x = surf$nu,
    y = surf$nu,
    z = surf$z,
    theta = 35,
    phi = 28,
    expand = 0.75,
    ticktype = "detailed",
    col = "navy",
    border = "royalblue",
    shade = 0.35,
    xlab = "U1 dof",
    ylab = "U2 dof",
    zlab = "C02_V07_V04",
    main = label,
    bty = "b2",
    colkey = FALSE
  )
}

draw_rho_lines <- function() {
  pairs <- data.frame(
    nu1 = c(2, 2, 2, 2),
    nu2 = c(2, 5, 8, 15),
    label = c("v1=v2=2", "v1=2, v2=5", "v1=2, v2=8", "v1=2, v2=15"),
    col = c("blue", "red", "green3", "grey65")
  )
  y_max <- max(df$distance[df$nu1 %in% pairs$nu1 & df$nu2 %in% pairs$nu2], na.rm = TRUE)
  plot(
    NA,
    xlim = range(df$rho, na.rm = TRUE),
    ylim = c(0, y_max * 1.05),
    xlab = "rho",
    ylab = "C02_V07_V04",
    main = "(c) Distance as a function of rho",
    bty = "l"
  )
  for (i in seq_len(nrow(pairs))) {
    sub <- df[df$nu1_round == pairs$nu1[i] & df$nu2_round == pairs$nu2[i], ]
    sub <- sub[order(sub$rho), ]
    lines(sub$rho, sub$distance, col = pairs$col[i], lwd = 1.7)
  }
  legend("topleft", legend = pairs$label, col = pairs$col, lty = 1, lwd = 1.7, bty = "n")
}

draw_nu2_lines <- function() {
  rho_value <- 0.5
  nu1_values <- c(2, 5, 8, 15)
  sub_all <- df[df$rho_round == round(rho_value, 10) & df$nu1 %in% nu1_values, ]
  y_max <- max(sub_all$distance, na.rm = TRUE)
  plot(
    NA,
    xlim = range(sub_all$nu2, na.rm = TRUE),
    ylim = c(0, y_max * 1.05),
    xlab = "v2 value",
    ylab = "C02_V07_V04",
    main = "(d) Distance as a function of v2, rho=0.5",
    bty = "l"
  )
  for (nu1_value in nu1_values) {
    sub <- sub_all[sub_all$nu1_round == nu1_value, ]
    sub <- sub[order(sub$nu2), ]
    col <- line_cols[as.character(nu1_value)]
    left <- sub[sub$nu2 < nu1_value, ]
    right <- sub[sub$nu2 >= nu1_value, ]
    if (nrow(left)) lines(left$nu2, left$distance, col = col, lwd = 1.5, lty = 6)
    if (nrow(right)) lines(right$nu2, right$distance, col = col, lwd = 1.5, lty = 1)
    peak <- sub[which.max(sub$distance), ]
    points(peak$nu2, peak$distance, pch = 16, col = col)
    abline(v = nu1_value, col = col, lty = 3, lwd = 0.6)
  }
  legend(
    "topright",
    legend = paste("v1 =", nu1_values),
    col = line_cols[as.character(nu1_values)],
    lty = 1,
    lwd = 1.5,
    bty = "n"
  )
}

draw_four_panel <- function(device_path = NULL, device = c("png", "pdf")) {
  device <- match.arg(device)
  if (device == "png") {
    png(device_path, width = 1600, height = 1200, res = 160)
  } else {
    pdf(device_path, width = 10, height = 7.5)
  }
  on.exit(dev.off(), add = TRUE)

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mfrow = c(2, 2), mar = c(3.5, 3.8, 3.2, 1.5), oma = c(0, 0, 1, 0))

  draw_surface(0.5, "(a) rho = 0.5")
  draw_surface(-0.5, "(b) rho = -0.5")
  draw_rho_lines()
  draw_nu2_lines()
}

draw_four_panel(png_path, "png")
draw_four_panel(pdf_path, "pdf")

cat("Plots written:\n")
cat("  ", png_path, "\n", sep = "")
cat("  ", pdf_path, "\n", sep = "")
