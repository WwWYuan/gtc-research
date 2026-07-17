#!/usr/bin/env bash
# Run once on a fresh Ubuntu 22.04 Azure VM.  It installs only the toolchain
# and R packages needed by the oracle runner; it does not launch an experiment.
set -euo pipefail

export DEBIAN_FRONTEND=noninteractive
export R_LIBS_USER="$HOME/R/library"
mkdir -p "$R_LIBS_USER"
touch "$HOME/.Renviron"
grep -qxF "R_LIBS_USER=$R_LIBS_USER" "$HOME/.Renviron" || echo "R_LIBS_USER=$R_LIBS_USER" >> "$HOME/.Renviron"
sudo apt-get update
sudo apt-get install -y --no-install-recommends \
  build-essential gfortran git tmux rsync \
  r-base r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev \
  libgsl-dev libmpfr-dev libgmp3-dev libfontconfig1-dev libharfbuzz-dev \
  libfribidi-dev libuv1-dev r-cran-gsl pandoc

Rscript - <<'RS'
options(repos = c(CRAN = "https://cloud.r-project.org"))
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
if (!requireNamespace("Matrix", quietly = TRUE) || packageVersion("Matrix") < "1.5.0") {
  install.packages(
    "https://cran.r-project.org/src/contrib/Archive/Matrix/Matrix_1.6-5.tar.gz",
    repos = NULL,
    type = "source"
  )
}
RS

Rscript - <<'RS'
options(repos = c(CRAN = "https://cloud.r-project.org"))
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
needed <- c("nvmix", "Matrix", "dplyr", "ggplot2", "tidyr", "knitr", "rmarkdown")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, Ncpus = max(1L, parallel::detectCores() - 1L))
stopifnot(vapply(needed, requireNamespace, logical(1), quietly = TRUE))
cat("R setup complete; nvmix ", as.character(packageVersion("nvmix")), "\n", sep = "")
RS
