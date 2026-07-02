source(file.path("scripts", "chapter3", "generate_ch3_smoke_data.R"))

pilot_output_path <- env_chr(
  "CH3_PILOT_OUTPUT_PATH",
  file.path("scripts", "chapter3", "data", "ch3_pilot_results.rds")
)
pilot_temp_dir <- env_chr(
  "CH3_PILOT_TEMP_DIR",
  file.path("scripts", "chapter3", "data", "pilot_parts")
)
dir.create(pilot_temp_dir, recursive = TRUE, showWarnings = FALSE)

pilot_n_values <- env_num_vec("CH3_PILOT_N_VALUES", c(200, 500, 1000))
pilot_reps <- env_int("CH3_PILOT_R", 20)
pilot_B <- env_int("CH3_PILOT_B", 50)
pilot_risk_n <- env_int("CH3_PILOT_RISK_N", 3000)
pilot_truth_n <- env_int("CH3_PILOT_TRUTH_N", 20000)
pilot_gaussian_ref_reps <- env_int("CH3_PILOT_TAIL_GAUSS_B", 20)
pilot_scenario_limit <- env_int("CH3_PILOT_SCENARIO_LIMIT", NA_integer_)

combine_tables <- function(parts, name) {
  do.call(rbind, lapply(parts, `[[`, name))
}

parts <- vector("list", length(pilot_n_values))
for (idx in seq_along(pilot_n_values)) {
  n_value <- as.integer(pilot_n_values[idx])
  part_path <- file.path(pilot_temp_dir, paste0("ch3_pilot_n", n_value, ".rds"))
  run_ch3_smoke(
    output_path = part_path,
    seed = 260626 + n_value,
    n = n_value,
    reps = pilot_reps,
    B = pilot_B,
    risk_n = pilot_risk_n,
    truth_n = pilot_truth_n,
    gaussian_ref_reps = pilot_gaussian_ref_reps,
    scenario_limit = pilot_scenario_limit,
    grid = "pilot"
  )
  parts[[idx]] <- readRDS(part_path)
}

combined <- parts[[1]]
combined$config$n <- as.integer(pilot_n_values)
combined$config$n_values <- as.integer(pilot_n_values)
combined$config$grid <- "pilot"
combined$config$reps <- pilot_reps
combined$config$B <- pilot_B
combined$config$risk_n <- pilot_risk_n
combined$config$truth_n <- pilot_truth_n
combined$config$tail_gaussian_ref_reps <- pilot_gaussian_ref_reps
combined$config$generated_at <- Sys.time()

table_names <- c(
  "model_results",
  "df_diagnostics",
  "risk_results",
  "truth_risk",
  "tail_summary",
  "tail_pairwise",
  "tail_screen",
  "timing_results",
  "ar_long",
  "consensus_long",
  "consensus_summary",
  "exchangeability",
  "k_curves"
)

for (name in table_names) {
  combined[[name]] <- combine_tables(parts, name)
}

combined$ar_bootstrap <- unlist(lapply(parts, `[[`, "ar_bootstrap"), recursive = FALSE)

saveRDS(combined, pilot_output_path)
message("Saved combined pilot RDS: ", normalizePath(pilot_output_path, mustWork = TRUE))
