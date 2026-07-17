# Contract test for the frozen C02 negative-correlation count definition.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "ar_counts.R"))
source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

stopifnot(identical(
  AR_CODEX_C02_REGION_DEFINITION,
  "nwse_new_antidiagonal_v1"
))
stopifnot(identical(GTC_C02_REGION_DEFINITION, AR_CODEX_C02_REGION_DEFINITION))

q <- 0.6
cases <- list(
  list(x = 0.1, y = 0.95, expected = c(A = 1, B = 0)),
  list(x = 0.9, y = 0.05, expected = c(A = 1, B = 0)),
  list(x = 0.9, y = 0.20, expected = c(A = 0, B = 1)),
  list(x = 0.1, y = 0.80, expected = c(A = 0, B = 1))
)

for (case in cases) {
  canonical <- ar_codex_pair_counts(case$x, case$y, q, "nwse_new")
  alias <- ar_codex_pair_counts(case$x, case$y, q, "nwse")
  screening <- nwse_new_pair_counts(case$x, case$y, q)
  stopifnot(
    identical(canonical, case$expected),
    identical(alias, canonical),
    identical(screening, canonical)
  )
}

set.seed(20260717)
x <- runif(40)
y <- runif(40)
for (q_test in c(0.55, 0.6, 0.75, 0.85)) {
  canonical <- ar_codex_pair_counts(x, y, q_test, "nwse_new")
  stopifnot(
    identical(nwse_new_pair_counts(x, y, q_test), canonical),
    identical(
      folded_pair_counts(x, y, q_test),
      ar_codex_pair_counts(x, y, q_test, "folded")
    )
  )
}

idx <- matrix(sample.int(length(x), length(x) * 5, replace = TRUE), nrow = length(x))
boot <- nwse_new_pair_counts_boot(x, y, q, idx)
for (b in seq_len(ncol(idx))) {
  expected <- ar_codex_pair_counts(x[idx[, b]], y[idx[, b]], q, "nwse_new")
  stopifnot(identical(unname(c(boot$A[b], boot$B[b])), unname(expected)))
}

azure_env <- new.env(parent = globalenv())
sys.source(
  file.path("scripts", "chapter4", "v4_GTCScreening", "oracle_azure_scripts", "gtc_screening_lib.R"),
  envir = azure_env
)
stopifnot(identical(
  azure_env$GTC_C02_REGION_DEFINITION,
  AR_CODEX_C02_REGION_DEFINITION
))
for (q_test in c(0.55, 0.6, 0.75, 0.85)) {
  stopifnot(identical(
    azure_env$nwse_new_pair_counts(x, y, q_test),
    ar_codex_pair_counts(x, y, q_test, "nwse_new")
  ))
}

cat("C02 region definition contract: PASS\n")
