# Compatibility layer from uncertainty-v2 raw outputs to the existing BIC/nu queues.

ar_codex_unc_v2_confirm_spec_from_task <- function(task_path = file.path(AR_CODEX_ROOT, "task.md")) {
  if (!file.exists(task_path)) stop("Missing task tracker: ", task_path, call. = FALSE)
  lines <- readLines(task_path, warn = FALSE)
  start <- grep("^### .*Approved BIC/Nu Confirmation Set", lines)
  if (!length(start)) stop("No approved BIC/Nu confirmation set found in task.md.", call. = FALSE)
  tail <- lines[start[length(start)]:length(lines)]
  next_header <- grep("^### ", tail[-1])
  if (length(next_header)) tail <- tail[seq_len(next_header[1])]

  value_after <- function(label) {
    hit <- grep(paste0("^- ", label, ":"), tail, fixed = FALSE)
    if (!length(hit)) stop("Missing confirmation field in task.md: ", label, call. = FALSE)
    sub(paste0("^- ", label, ":\\s*"), "", tail[hit[1]])
  }
  ticks <- function(x) {
    m <- gregexpr("`([^`]+)`", x, perl = TRUE)[[1]]
    if (m[1] < 0) return(character())
    gsub("`", "", regmatches(x, list(m))[[1]], fixed = TRUE)
  }
  parse_range <- function(x) {
    tx <- ticks(x)[1]
    if (is.na(tx)) stop("Replicate range must be written in backticks.", call. = FALSE)
    parts <- strsplit(tx, ":", fixed = TRUE)[[1]]
    if (length(parts) == 2L) return(seq.int(as.integer(parts[1]), as.integer(parts[2])))
    as.integer(strsplit(tx, ",", fixed = TRUE)[[1]])
  }

  list(
    experiment = "uncertainty_v2_confirm",
    sample_size = as.integer(ticks(value_after("Sample size"))[1]),
    reps = parse_range(value_after("Replicates")),
    negative_scenarios = ticks(value_after("Negative/mixed scenarios")),
    positive_scenarios = ticks(value_after("Positive baseline scenario")),
    negative_truths = ticks(value_after("Negative/mixed truth cases")),
    positive_truths = ticks(value_after("Positive baseline truth cases")),
    negative_methods = ticks(value_after("Negative/mixed methods")),
    positive_methods = ticks(value_after("Positive baseline methods"))
  )
}

ar_codex_unc_v2_confirm_raw_path <- function(scenario, truth_case, sample_size, rep_id) {
  file.path(
    AR_CODEX_ROOT, "results", "bootstrap_uncertainty_v2", "production", "raw",
    scenario, truth_case, sprintf("n_%04d", sample_size), sprintf("rep_%03d.rds", rep_id)
  )
}

ar_codex_unc_v2_legacy_positive_raw_path <- function(scenario, truth_case, rep_id) {
  gap <- sub("^gt_", "", truth_case)
  file.path(
    AR_CODEX_ROOT, "results", "bootstrap_uncertainty", "production", "raw",
    scenario, gap, sprintf("rep_%03d.rds", rep_id)
  )
}

ar_codex_unc_v2_settings_for_confirmation <- function(methods, sample_size) {
  settings <- ar_codex_unc_v2_settings("production")
  settings$mode <- "production"
  settings$primary_n <- sample_size
  settings$sample_sizes <- sample_size
  settings$variants <- methods
  settings$workers <- 1L
  settings
}

ar_codex_unc_v2_confirm_ensure_trees <- function(obj, methods, sample_size) {
  settings <- ar_codex_unc_v2_settings_for_confirmation(methods, sample_size)
  if (is.null(obj$settings$K_range)) obj$settings$K_range <- settings$K_range
  if (is.null(obj$settings$linkage)) obj$settings$linkage <- settings$linkage
  if (is.null(obj$settings$q)) obj$settings$q <- settings$q
  if (is.null(obj$settings$B)) obj$settings$B <- settings$B
  for (method in methods) {
    if (is.null(obj$variants[[method]])) next
    if (is.null(obj$variants[[method]]$median_tree)) {
      obj$variants[[method]]$median_tree <- ar_codex_unc_v2_tree_summary(
        obj$variants[[method]]$D_median,
        obj$S_true,
        settings
      )
    }
  }
  obj
}

ar_codex_unc_v2_materialize_positive_t_raw <- function(scenario, truth_case, sample_size, rep_id, methods) {
  out_path <- ar_codex_unc_v2_confirm_raw_path(scenario, truth_case, sample_size, rep_id)
  if (file.exists(out_path)) return(ar_codex_unc_v2_confirm_ensure_trees(readRDS(out_path), methods, sample_size))

  settings <- ar_codex_unc_v2_settings_for_confirmation(methods, sample_size)
  scenarios <- ar_codex_unc_v2_sigma_scenarios(FALSE)
  truths <- ar_codex_unc_v2_truth_cases()
  if (!scenario %in% names(scenarios)) stop("Unknown confirmation scenario: ", scenario, call. = FALSE)
  if (!truth_case %in% names(truths)) stop("Unknown confirmation truth case: ", truth_case, call. = FALSE)

  scenario_ids <- seq_along(settings$scenario_names)
  names(scenario_ids) <- settings$scenario_names
  truth_ids <- seq_along(names(ar_codex_unc_v2_truth_cases()))
  names(truth_ids) <- names(ar_codex_unc_v2_truth_cases())
  scenario_id <- if (scenario %in% names(scenario_ids)) scenario_ids[[scenario]] else length(scenario_ids) + match(scenario, names(scenarios))
  truth_id <- truth_ids[[truth_case]]

  truth <- truths[[truth_case]]
  true_labels <- as.integer(factor(truth$nu, levels = unique(truth$nu)))
  sigma_seed <- settings$seed_base + scenario_id * 100000L + rep_id
  data_seed <- settings$seed_base + scenario_id * 100000L + truth_id * 10000L + rep_id
  subsample_seed <- data_seed + 5000L
  boot_seed <- settings$seed_base + scenario_id * 100000L + truth_id * 10000L + sample_size * 10L + rep_id

  sigma_obj <- scenarios[[scenario]](length(truth$nu), true_labels, sigma_seed)
  sigma_diag <- ar_codex_unc_v2_sigma_diagnostics(
    sigma_obj$Sigma, scenario, truth_case, rep_id, sigma_seed,
    repair_status = sigma_obj$repair_status, jitter = sigma_obj$jitter
  )
  set.seed(data_seed)
  U_primary <- sim_grouped_t_copula(sample_size, truth$nu, sigma_obj$Sigma)
  subsample_indices <- list()
  subsample_indices[[as.character(sample_size)]] <- seq_len(sample_size)
  boot_indices <- ar_codex_unc_v2_bootstrap_indices(seq_len(sample_size), settings$B, boot_seed)
  variants <- list()
  for (method in methods) {
    variants[[method]] <- ar_codex_unc_v2_compute_variant(
      U_primary = U_primary,
      row_ids = seq_len(sample_size),
      boot_indices = boot_indices,
      variant = method,
      settings = settings,
      true_labels = true_labels
    )
  }
  obj <- list(
    experiment = "bootstrap_uncertainty_v2",
    mode = "production",
    scenario = scenario,
    truth_case = truth_case,
    truth_role = truth$role,
    sample_size = sample_size,
    rep = rep_id,
    settings = settings,
    data_seed = data_seed,
    sigma_seed = sigma_seed,
    subsample_seed = subsample_seed,
    bootstrap_seed = boot_seed,
    nu = truth$nu,
    S_true = true_labels,
    Sigma = sigma_obj$Sigma,
    Sigma_diagnostics = sigma_diag,
    U_1000 = U_primary,
    subsample_indices = subsample_indices,
    row_ids = seq_len(sample_size),
    bootstrap_indices = boot_indices,
    variants = variants
  )
  ar_codex_save_rds(obj, out_path)
  ar_codex_unc_v2_confirm_ensure_trees(obj, methods, sample_size)
}

ar_codex_unc_v2_load_confirmation_obj <- function(scenario, truth_case, sample_size, rep_id, methods) {
  raw_path <- ar_codex_unc_v2_confirm_raw_path(scenario, truth_case, sample_size, rep_id)
  if (file.exists(raw_path)) return(ar_codex_unc_v2_confirm_ensure_trees(readRDS(raw_path), methods, sample_size))

  legacy_path <- ar_codex_unc_v2_legacy_positive_raw_path(scenario, truth_case, rep_id)
  if (file.exists(legacy_path)) {
    legacy <- readRDS(legacy_path)
    obj <- list(
      experiment = "bootstrap_uncertainty_v2",
      mode = "production",
      scenario = scenario,
      truth_case = truth_case,
      truth_role = "grouped",
      sample_size = legacy$settings$n,
      rep = legacy$rep,
      settings = legacy$settings,
      data_seed = legacy$seed,
      sigma_seed = NA_integer_,
      nu = legacy$nu,
      S_true = legacy$S_true,
      Sigma = legacy$Sigma,
      Sigma_diagnostics = data.frame(),
      U_1000 = legacy$U,
      row_ids = seq_len(nrow(legacy$U)),
      bootstrap_indices = legacy$bootstrap_indices,
      variants = legacy$variants
    )
    return(ar_codex_unc_v2_confirm_ensure_trees(obj, methods, sample_size))
  }

  if (scenario %in% c("equicorr_030", "equicorr_085") && truth_case %in% c("t_small_nu", "t_large_nu")) {
    return(ar_codex_unc_v2_materialize_positive_t_raw(scenario, truth_case, sample_size, rep_id, methods))
  }

  stop("Missing confirmation raw object for ", scenario, "/", truth_case, "/n=", sample_size, "/rep=", rep_id, call. = FALSE)
}

ar_codex_unc_v2_confirm_layer1_row <- function(experiment, obj, method, synthetic_rep, original_rep) {
  v <- obj$variants[[method]]
  if (is.null(v)) stop("Method ", method, " is unavailable for ", obj$scenario, "/", obj$truth_case, " rep ", original_rep, call. = FALSE)
  mt <- v$median_tree
  sep <- ar_codex_unc_v2_separation(v$D_median, obj$S_true)
  data.frame(
    experiment = experiment,
    tier = "confirm",
    design = "uncertainty_v2",
    scenario = obj$scenario,
    truth_case = obj$truth_case,
    truth_role = obj$truth_role,
    original_rep = original_rep,
    method = method,
    rep = synthetic_rep,
    run_mode = "uncertainty_v2_confirm",
    n = obj$sample_size,
    B = obj$settings$B,
    q = obj$settings$q,
    linkage = obj$settings$linkage,
    K_range = paste(obj$settings$K_range, collapse = " "),
    K_knee = mt$K_knee,
    K_bic = NA_integer_,
    selected_K = mt$K_knee,
    ARI = mt$ARI_knee,
    ARI_knee = mt$ARI_knee,
    ARI_bic = NA_real_,
    oracle_ARI = mt$oracle_ARI,
    runtime_sec = NA_real_,
    failure = FALSE,
    nan_count = NA_integer_,
    zero_count = NA_integer_,
    within_mean = sep$within_mean,
    between_mean = sep$between_mean,
    separation = sep$separation,
    data_seed = obj$data_seed,
    sigma_seed = obj$sigma_seed,
    S_true = ar_codex_group_string_safe(obj$S_true),
    S_oracle = ar_codex_group_string_safe(mt$S_oracle),
    S_star_knee = ar_codex_group_string_safe(mt$S_star_knee),
    S_star_bic = NA_character_,
    wcss_values = paste(signif(mt$wcss_vals, 12), collapse = " "),
    stringsAsFactors = FALSE
  )
}

ar_codex_unc_v2_confirm_candidate_rows <- function(experiment, obj, method, synthetic_rep) {
  candidates <- obj$variants[[method]]$median_tree$candidates
  do.call(rbind, lapply(names(candidates), function(k) {
    data.frame(
      experiment = experiment,
      tier = "confirm",
      design = "uncertainty_v2",
      scenario = obj$scenario,
      truth_case = obj$truth_case,
      original_rep = obj$rep,
      method = method,
      rep = synthetic_rep,
      K = as.integer(k),
      S_vector = ar_codex_group_string_safe(candidates[[k]]),
      stringsAsFactors = FALSE
    )
  }))
}

ar_codex_prepare_uncertainty_v2_confirmation_layer1 <- function(force = identical(tolower(Sys.getenv("AR_CODEX_CONFIRM_FORCE", unset = "false")), "true")) {
  spec <- ar_codex_unc_v2_confirm_spec_from_task()
  experiment <- spec$experiment
  out_dir <- ar_codex_layer1_dir(experiment)
  done <- file.exists(file.path(out_dir, "candidate_structures.csv")) &&
    file.exists(file.path(out_dir, "layer1_replicates.csv"))
  if (done && !force) return(invisible(experiment))

  dir.create(file.path(out_dir, "data"), recursive = TRUE, showWarnings = FALSE)
  rows <- list()
  candidates <- list()
  manifest <- list()
  synthetic_rep <- 0L

  add_block <- function(scenarios, truths, methods) {
    for (scenario in scenarios) {
      for (truth_case in truths) {
        for (rep_id in spec$reps) {
          synthetic_rep <<- synthetic_rep + 1L
          obj <- ar_codex_unc_v2_load_confirmation_obj(scenario, truth_case, spec$sample_size, rep_id, methods)
          data_obj <- list(
            U = obj$U_1000,
            rep = synthetic_rep,
            original_rep = rep_id,
            scenario = scenario,
            truth_case = truth_case,
            truth_role = obj$truth_role,
            data_seed = obj$data_seed,
            sigma_seed = obj$sigma_seed,
            Sigma = obj$Sigma,
            Sigma_diagnostics = obj$Sigma_diagnostics,
            dof_true = obj$nu,
            S_true = obj$S_true
          )
          ar_codex_save_rds(data_obj, ar_codex_layer1_data_path(experiment, synthetic_rep))
          manifest[[length(manifest) + 1L]] <<- data.frame(
            experiment = experiment,
            rep = synthetic_rep,
            scenario = scenario,
            truth_case = truth_case,
            original_rep = rep_id,
            n = nrow(data_obj$U),
            methods = paste(methods, collapse = " "),
            stringsAsFactors = FALSE
          )
          for (method in methods) {
            rows[[length(rows) + 1L]] <<- ar_codex_unc_v2_confirm_layer1_row(experiment, obj, method, synthetic_rep, rep_id)
            candidates[[length(candidates) + 1L]] <<- ar_codex_unc_v2_confirm_candidate_rows(experiment, obj, method, synthetic_rep)
          }
        }
      }
    }
  }

  add_block(spec$negative_scenarios, spec$negative_truths, spec$negative_methods)
  add_block(spec$positive_scenarios, spec$positive_truths, spec$positive_methods)

  layer_rows <- do.call(rbind, rows)
  candidate_rows <- do.call(rbind, candidates)
  manifest_rows <- do.call(rbind, manifest)
  ar_codex_write_csv(layer_rows, file.path(out_dir, "layer1_replicates.csv"))
  ar_codex_write_csv(candidate_rows, file.path(out_dir, "candidate_structures.csv"))
  ar_codex_write_csv(manifest_rows, file.path(out_dir, "confirmation_manifest.csv"))
  ar_codex_save_rds(list(spec = spec, manifest = manifest_rows, generated_at = ar_codex_timestamp()), file.path(out_dir, "metadata.rds"))
  invisible(experiment)
}
