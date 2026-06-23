# V2 Layer 3: selected-structure nu re-estimation and MAE queue.

ar_codex_nu_experiment_dir <- function(experiment) {
  file.path(AR_CODEX_PATHS$results_nu_queue, experiment)
}

ar_codex_nu_cache_file <- function(experiment, strategy, cache_key) {
  file.path(ar_codex_nu_experiment_dir(experiment), "cache", strategy, paste0(cache_key, ".rds"))
}

ar_codex_parse_numeric_string <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(numeric())
  as.numeric(strsplit(trimws(x), "\\s+")[[1]])
}

ar_codex_true_nu_for_job <- function(experiment, rep_id) {
  data_path <- ar_codex_layer1_data_path(experiment, rep_id)
  if (file.exists(data_path)) {
    data_obj <- readRDS(data_path)
    if (!is.null(data_obj$dof_true)) return(as.numeric(data_obj$dof_true))
  }
  AR_CODEX_DOF_TRUE
}

ar_codex_nu_mae_row <- function(job, fit_row, fit_source = "nu_fit_cache",
                                true_nu = ar_codex_true_nu_for_job(job$experiment, job$rep)) {
  S <- ar_codex_parse_group_string(job$S_vector)
  S <- ar_codex_normalize_grouping(S)
  nu_hat <- ar_codex_parse_numeric_string(fit_row$nu_hat)
  if (length(nu_hat) < max(S)) {
    stop("nu_hat length is incompatible with selected grouping", call. = FALSE)
  }
  nu_by_variable <- nu_hat[S]
  abs_error <- abs(nu_by_variable - true_nu)
  data.frame(
    experiment = job$experiment,
    tier = job$tier,
    design = job$design,
    method = job$method,
    rep = job$rep,
    selection_source = job$selection_source,
    K = length(unique(S)),
    S_vector = job$S_vector,
    cache_key = job$cache_key,
    status = fit_row$status,
    error = fit_row$error,
    fit_strategy = fit_row$fit_strategy,
    initialization_strategy = fit_row$initialization_strategy,
    optimizer_strategy = fit_row$optimizer_strategy,
    scale_strategy = fit_row$scale_strategy,
    fit_source = fit_source,
    runtime_sec = fit_row$runtime_sec,
    nu_hat = fit_row$nu_hat,
    nu_by_variable = ar_codex_numeric_string(nu_by_variable),
    true_nu_by_variable = ar_codex_numeric_string(true_nu),
    abs_error_by_variable = ar_codex_numeric_string(abs_error),
    mae_variable = mean(abs_error, na.rm = TRUE),
    max_abs_error_variable = max(abs_error, na.rm = TRUE),
    completed_at = ar_codex_timestamp(),
    stringsAsFactors = FALSE
  )
}

ar_codex_nu_variable_rows <- function(mae_row) {
  S <- ar_codex_parse_group_string(mae_row$S_vector)
  nu_by_variable <- ar_codex_parse_numeric_string(mae_row$nu_by_variable)
  true_nu <- ar_codex_parse_numeric_string(mae_row$true_nu_by_variable)
  abs_error <- ar_codex_parse_numeric_string(mae_row$abs_error_by_variable)
  data.frame(
    experiment = mae_row$experiment,
    tier = mae_row$tier,
    design = mae_row$design,
    method = mae_row$method,
    rep = mae_row$rep,
    selection_source = mae_row$selection_source,
    variable = seq_along(S),
    selected_group = S,
    true_nu = true_nu,
    nu_hat_variable = nu_by_variable,
    abs_error = abs_error,
    stringsAsFactors = FALSE
  )
}

ar_codex_create_nu_queue <- function(experiment,
                                    strategy = Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")) {
  layer1_dir <- ar_codex_layer1_dir(experiment)
  merged_path <- file.path(layer1_dir, "layer1_replicates_with_bic.csv")
  layer1_path <- file.path(layer1_dir, "layer1_replicates.csv")
  if (!file.exists(layer1_path)) stop("Missing Layer 1 replicates: ", layer1_path, call. = FALSE)
  rows <- if (file.exists(merged_path)) {
    utils::read.csv(merged_path, check.names = FALSE)
  } else {
    utils::read.csv(layer1_path, check.names = FALSE)
  }

  maps <- list()
  counter <- 0L
  for (i in seq_len(nrow(rows))) {
    for (source_name in c("S_star_knee", "S_star_bic")) {
      S_text <- rows[[source_name]][i]
      if (is.na(S_text) || !nzchar(S_text)) next
      S <- ar_codex_parse_group_string(S_text)
      if (!length(S) || anyNA(S)) next
      counter <- counter + 1L
      S <- ar_codex_normalize_grouping(S)
      maps[[counter]] <- data.frame(
        experiment = rows$experiment[i],
        tier = rows$tier[i],
        design = rows$design[i],
        method = rows$method[i],
        rep = rows$rep[i],
        selection_source = source_name,
        K = length(unique(S)),
        S_vector = ar_codex_group_string_safe(S),
        cache_key = ar_codex_cache_key(rows$experiment[i], rows$rep[i], S),
        stringsAsFactors = FALSE
      )
    }
  }
  selection_map <- if (length(maps)) do.call(rbind, maps) else data.frame()
  jobs <- selection_map[!duplicated(selection_map$cache_key), c(
    "experiment", "tier", "design", "rep", "K", "S_vector", "cache_key"
  )]
  jobs <- jobs[order(jobs$rep, jobs$K, jobs$cache_key), , drop = FALSE]

  out_dir <- ar_codex_nu_experiment_dir(experiment)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ar_codex_write_csv(selection_map, file.path(out_dir, "nu_selection_map.csv"))
  ar_codex_write_csv(jobs, file.path(out_dir, "nu_jobs.csv"))
  list(selection_map = selection_map, jobs = jobs)
}

ar_codex_try_bic_cache_for_nu <- function(experiment, strategy, cache_key,
                                          allow_non_success = TRUE) {
  bic_cache <- ar_codex_bic_cache_file(experiment, strategy, cache_key)
  if (!file.exists(bic_cache)) return(NULL)
  row <- readRDS(bic_cache)$row
  if (!identical(row$status, "success") && !allow_non_success) return(NULL)
  row
}

ar_codex_run_nu_one_job <- function(job,
                                   strategy = Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default"),
                                   reuse_bic_cache = identical(tolower(Sys.getenv("AR_CODEX_NU_REUSE_BIC_CACHE", unset = "true")), "true"),
                                   reuse_bic_non_success = identical(tolower(Sys.getenv("AR_CODEX_NU_REUSE_BIC_NON_SUCCESS", unset = "true")), "true")) {
  cache_file <- ar_codex_nu_cache_file(job$experiment, strategy, job$cache_key)
  if (file.exists(cache_file)) return(readRDS(cache_file)$row)

  if (reuse_bic_cache) {
    bic_row <- ar_codex_try_bic_cache_for_nu(
      job$experiment,
      strategy,
      job$cache_key,
      allow_non_success = reuse_bic_non_success
    )
    if (!is.null(bic_row)) {
      bic_row$fit_source <- if (identical(bic_row$status, "success")) {
        "bic_cache"
      } else {
        "bic_cache_non_success"
      }
      ar_codex_save_rds(list(row = bic_row), cache_file)
      return(bic_row)
    }
  }

  data_obj <- readRDS(ar_codex_layer1_data_path(job$experiment, job$rep))
  S <- ar_codex_parse_group_string(job$S_vector)
  t0 <- proc.time()
  fit_try <- tryCatch(
    ar_codex_fit_timeout(
      ar_codex_fit_grouped_student(data_obj$U, S, strategy = strategy),
      timeout_sec = AR_CODEX_BIC_TIMEOUT_SEC
    ),
    error = function(e) e
  )
  runtime_sec <- (proc.time() - t0)[["elapsed"]]
  if (inherits(fit_try, "error")) {
    row <- ar_codex_bic_result_row(job, status = "failed", error = conditionMessage(fit_try), strategy = strategy, runtime_sec = runtime_sec)
  } else {
    row <- ar_codex_bic_result_row(job, fit_obj = fit_try, strategy = strategy, runtime_sec = runtime_sec)
  }
  row$fit_source <- "nu_fit"
  ar_codex_save_rds(list(row = row), cache_file)
  row
}

ar_codex_run_nu_queue <- function(experiment,
                                 shard_id = as.integer(Sys.getenv("AR_CODEX_SHARD_ID", unset = "1")),
                                 shard_count = as.integer(Sys.getenv("AR_CODEX_SHARD_COUNT", unset = "1")),
                                 max_jobs = as.integer(Sys.getenv("AR_CODEX_MAX_JOBS", unset = "0")),
                                 strategy = Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")) {
  queue_path <- file.path(ar_codex_nu_experiment_dir(experiment), "nu_jobs.csv")
  if (!file.exists(queue_path)) ar_codex_create_nu_queue(experiment, strategy)
  jobs <- utils::read.csv(queue_path, check.names = FALSE)
  if (shard_id < 1L || shard_count < 1L || shard_id > shard_count) {
    stop("Invalid shard settings: shard_id=", shard_id, ", shard_count=", shard_count, call. = FALSE)
  }
  idx <- seq_len(nrow(jobs))
  jobs <- jobs[((idx - 1L) %% shard_count + 1L) == shard_id, , drop = FALSE]
  if (max_jobs > 0L) jobs <- head(jobs, max_jobs)

  shard_file <- file.path(
    ar_codex_nu_experiment_dir(experiment),
    "shards",
    sprintf("%s_%s_shard%03d_of%03d.csv", experiment, strategy, shard_id, shard_count)
  )
  completed <- character()
  if (file.exists(shard_file)) {
    completed <- utils::read.csv(shard_file, check.names = FALSE)$cache_key
  }

  used <- 0L
  rows <- list()
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i, , drop = FALSE]
    if (job$cache_key %in% completed) next
    row <- ar_codex_run_nu_one_job(job, strategy = strategy)
    ar_codex_append_csv_row(row, shard_file)
    used <- used + 1L
    rows[[used]] <- row
  }
  list(
    experiment = experiment,
    shard_file = shard_file,
    processed = used,
    rows = if (length(rows)) do.call(rbind, rows) else data.frame()
  )
}

ar_codex_collect_nu_cache_rows <- function(experiment, strategy = "warm_joint_default") {
  cache_dir <- file.path(ar_codex_nu_experiment_dir(experiment), "cache", strategy)
  if (!dir.exists(cache_dir)) return(data.frame())
  files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(files)) return(data.frame())
  do.call(rbind, lapply(files, function(path) readRDS(path)$row))
}

ar_codex_merge_nu_queue <- function(experiment,
                                   strategy = Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")) {
  out_dir <- ar_codex_nu_experiment_dir(experiment)
  if (!file.exists(file.path(out_dir, "nu_selection_map.csv"))) ar_codex_create_nu_queue(experiment, strategy)
  selection_map <- utils::read.csv(file.path(out_dir, "nu_selection_map.csv"), check.names = FALSE)
  cache_rows <- ar_codex_collect_nu_cache_rows(experiment, strategy)
  if (!nrow(cache_rows)) {
    stop("No nu cache rows found for experiment: ", experiment, call. = FALSE)
  }
  fit_rows <- merge(selection_map, cache_rows, by = "cache_key", all.x = TRUE, suffixes = c("_selection", ""))
  mae_rows <- do.call(rbind, lapply(seq_len(nrow(fit_rows)), function(i) {
    row <- fit_rows[i, , drop = FALSE]
    job <- data.frame(
      experiment = row$experiment_selection,
      tier = row$tier_selection,
      design = row$design_selection,
      method = row$method,
      rep = row$rep_selection,
      selection_source = row$selection_source,
      S_vector = row$S_vector_selection,
      cache_key = row$cache_key,
      stringsAsFactors = FALSE
    )
    true_nu <- ar_codex_true_nu_for_job(job$experiment, job$rep)
    fit_row <- data.frame(
      status = row$status,
      error = row$error,
      fit_strategy = row$fit_strategy,
      initialization_strategy = row$initialization_strategy,
      optimizer_strategy = row$optimizer_strategy,
      scale_strategy = row$scale_strategy,
      runtime_sec = row$runtime_sec,
      nu_hat = row$nu_hat,
      stringsAsFactors = FALSE
    )
    if (is.na(fit_row$status) || !identical(fit_row$status, "success")) {
      return(data.frame(
        experiment = job$experiment,
        tier = job$tier,
        design = job$design,
        method = job$method,
        rep = job$rep,
        selection_source = job$selection_source,
        K = length(unique(ar_codex_parse_group_string(job$S_vector))),
        S_vector = job$S_vector,
        cache_key = job$cache_key,
        status = ifelse(is.na(fit_row$status), "missing", fit_row$status),
        error = fit_row$error,
        fit_strategy = fit_row$fit_strategy,
        initialization_strategy = fit_row$initialization_strategy,
        optimizer_strategy = fit_row$optimizer_strategy,
        scale_strategy = fit_row$scale_strategy,
        fit_source = if ("fit_source" %in% names(row)) row$fit_source else NA_character_,
        runtime_sec = fit_row$runtime_sec,
        nu_hat = NA_character_,
        nu_by_variable = NA_character_,
        true_nu_by_variable = ar_codex_numeric_string(true_nu),
        abs_error_by_variable = NA_character_,
        mae_variable = NA_real_,
        max_abs_error_variable = NA_real_,
        completed_at = ar_codex_timestamp(),
        stringsAsFactors = FALSE
      ))
    }
    fit_source <- if ("fit_source" %in% names(row) && !is.na(row$fit_source)) row$fit_source else "nu_fit_cache"
    ar_codex_nu_mae_row(job, fit_row, fit_source = fit_source, true_nu = true_nu)
  }))

  variable_rows <- do.call(rbind, lapply(seq_len(nrow(mae_rows)), function(i) {
    row <- mae_rows[i, , drop = FALSE]
    if (!identical(row$status, "success")) return(NULL)
    ar_codex_nu_variable_rows(row)
  }))
  if (is.null(variable_rows)) variable_rows <- data.frame()

  summary <- aggregate(
    cbind(mae_variable, max_abs_error_variable, runtime_sec) ~ method + selection_source,
    data = mae_rows,
    FUN = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  )
  names(summary)[names(summary) == "runtime_sec"] <- "runtime_sec_mean"

  ar_codex_write_csv(cache_rows, file.path(out_dir, sprintf("nu_job_status_%s.csv", strategy)))
  ar_codex_write_csv(mae_rows, file.path(out_dir, sprintf("nu_mae_results_%s.csv", strategy)))
  ar_codex_write_csv(variable_rows, file.path(out_dir, sprintf("nu_variable_errors_%s.csv", strategy)))
  ar_codex_write_csv(summary, file.path(out_dir, sprintf("nu_mae_summary_%s.csv", strategy)))
  list(results = mae_rows, variable_errors = variable_rows, summary = summary)
}
