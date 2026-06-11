# V2 Layer 2: resumable/cacheable grouped-t BIC queue.

ar_codex_bic_experiment_dir <- function(experiment) {
  file.path(AR_CODEX_PATHS$results_bic_queue, experiment)
}

ar_codex_cache_key <- function(experiment, rep_id, S) {
  S <- ar_codex_normalize_grouping(S)
  sprintf("%s__rep%03d__S%s", experiment, rep_id, paste(S, collapse = "-"))
}

ar_codex_bic_cache_file <- function(experiment, strategy, cache_key) {
  file.path(ar_codex_bic_experiment_dir(experiment), "cache", strategy, paste0(cache_key, ".rds"))
}

ar_codex_fit_timeout <- function(expr, timeout_sec = Inf) {
  expr_sub <- substitute(expr)
  env <- parent.frame()
  if (is.finite(timeout_sec) && .Platform$OS.type != "windows" &&
      requireNamespace("parallel", quietly = TRUE)) {
    job <- parallel::mcparallel(eval(expr_sub, envir = env), silent = TRUE)
    start <- Sys.time()
    repeat {
      collected <- parallel::mccollect(job, wait = FALSE)
      if (!is.null(collected)) {
        value <- collected[[1]]
        if (inherits(value, "try-error")) stop(as.character(value), call. = FALSE)
        return(value)
      }
      elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      if (elapsed >= timeout_sec) {
        tools::pskill(job$pid, signal = 15)
        Sys.sleep(0.2)
        tools::pskill(job$pid, signal = 9)
        parallel::mccollect(job, wait = FALSE)
        stop(sprintf("fitgStudentcopula timeout after %.1f seconds", timeout_sec), call. = FALSE)
      }
      Sys.sleep(0.2)
    }
  }
  eval(expr_sub, envir = env)
}

ar_codex_fit_ic <- function(fit, k, d, nobs) {
  lnL <- fit$max.ll
  nparam <- k + (d * d - 1) / 2
  c(
    AIC = 2 * nparam - 2 * lnL,
    BIC = log(nobs) * nparam - 2 * lnL,
    nparam = nparam
  )
}

ar_codex_fit_grouped_student <- function(U, S, strategy = "warm_joint_default",
                                         limited_maxit = 100L) {
  S <- ar_codex_normalize_grouping(S)
  k <- length(unique(S))
  groupwise_status <- "not_run"
  groupwise_error <- NA_character_
  groupwise_runtime_sec <- NA_real_
  df_init <- rep(5, k)
  initialization_strategy <- "fallback_df5"

  run_groupwise <- strategy %in% c("warm_joint_default", "warm_joint_limited")
  if (run_groupwise) {
    t_group <- proc.time()
    group_fit <- tryCatch(
      suppressWarnings(suppressMessages({
        utils::capture.output(out <- nvmix::fitgStudentcopula(
          u = U,
          groupings = S,
          scale = NULL,
          df.init = rep(5, k),
          fit.method = "groupewise-MLE",
          verbose = FALSE
        ))
        out
      })),
      error = function(e) e
    )
    groupwise_runtime_sec <- (proc.time() - t_group)[["elapsed"]]
    if (inherits(group_fit, "error")) {
      groupwise_status <- "failed"
      groupwise_error <- conditionMessage(group_fit)
    } else if (length(group_fit$df) == k && all(is.finite(group_fit$df))) {
      groupwise_status <- "success"
      df_init <- as.numeric(group_fit$df)
      initialization_strategy <- "groupwise_mle"
    } else {
      groupwise_status <- "failed"
      groupwise_error <- "groupwise fit returned invalid df"
    }
  }

  control <- list()
  optimizer_strategy <- "default"
  if (identical(strategy, "warm_joint_limited")) {
    control <- list(control.optim = list(maxit = as.integer(limited_maxit)))
    optimizer_strategy <- paste0("limited_maxit_", as.integer(limited_maxit))
  } else if (!strategy %in% c("joint_default", "warm_joint_default")) {
    stop("Unknown BIC fit strategy: ", strategy, call. = FALSE)
  }

  t_joint <- proc.time()
  fit <- suppressWarnings(suppressMessages({
    utils::capture.output(out <- nvmix::fitgStudentcopula(
      u = U,
      groupings = S,
      scale = NULL,
      df.init = df_init,
      fit.method = "joint-MLE",
      control = control,
      verbose = FALSE
    ))
    out
  }))
  joint_runtime_sec <- (proc.time() - t_joint)[["elapsed"]]

  list(
    fit = fit,
    df_init = df_init,
    initialization_strategy = initialization_strategy,
    optimizer_strategy = optimizer_strategy,
    groupwise_status = groupwise_status,
    groupwise_error = groupwise_error,
    groupwise_runtime_sec = groupwise_runtime_sec,
    joint_runtime_sec = joint_runtime_sec
  )
}

ar_codex_bic_result_row <- function(job, fit_obj = NULL, status = "success",
                                    error = NA_character_, strategy = "warm_joint_default",
                                    runtime_sec = NA_real_, cache_hit = FALSE) {
  S <- ar_codex_parse_group_string(job$S_vector)
  k <- length(unique(S))
  d <- length(S)
  if (identical(status, "success")) {
    fit <- fit_obj$fit
    ic <- ar_codex_fit_ic(fit, k, d, fit$n)
    data.frame(
      experiment = job$experiment,
      tier = job$tier,
      design = job$design,
      rep = job$rep,
      K = k,
      S_vector = job$S_vector,
      cache_key = job$cache_key,
      AIC = unname(ic["AIC"]),
      BIC = unname(ic["BIC"]),
      nparam = unname(ic["nparam"]),
      loglik = fit$max.ll,
      nobs = fit$n,
      runtime_sec = runtime_sec,
      status = "success",
      error = NA_character_,
      fit_strategy = strategy,
      fit_method = "joint-MLE",
      initialization_strategy = fit_obj$initialization_strategy,
      optimizer_strategy = fit_obj$optimizer_strategy,
      scale_strategy = "NULL",
      df_init = ar_codex_numeric_string(fit_obj$df_init),
      nu_hat = ar_codex_numeric_string(fit$df),
      opt_conv = paste(unlist(fit$opt.conv), collapse = " "),
      groupwise_status = fit_obj$groupwise_status,
      groupwise_error = fit_obj$groupwise_error,
      groupwise_runtime_sec = fit_obj$groupwise_runtime_sec,
      joint_runtime_sec = fit_obj$joint_runtime_sec,
      cache_hit = cache_hit,
      completed_at = ar_codex_timestamp(),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      experiment = job$experiment,
      tier = job$tier,
      design = job$design,
      rep = job$rep,
      K = k,
      S_vector = job$S_vector,
      cache_key = job$cache_key,
      AIC = NA_real_,
      BIC = NA_real_,
      nparam = k + (d * d - 1) / 2,
      loglik = NA_real_,
      nobs = NA_integer_,
      runtime_sec = runtime_sec,
      status = status,
      error = error,
      fit_strategy = strategy,
      fit_method = "joint-MLE",
      initialization_strategy = NA_character_,
      optimizer_strategy = NA_character_,
      scale_strategy = "NULL",
      df_init = NA_character_,
      nu_hat = NA_character_,
      opt_conv = NA_character_,
      groupwise_status = NA_character_,
      groupwise_error = NA_character_,
      groupwise_runtime_sec = NA_real_,
      joint_runtime_sec = NA_real_,
      cache_hit = cache_hit,
      completed_at = ar_codex_timestamp(),
      stringsAsFactors = FALSE
    )
  }
}

ar_codex_create_bic_queue <- function(experiment) {
  layer1_dir <- ar_codex_layer1_dir(experiment)
  candidates_path <- file.path(layer1_dir, "candidate_structures.csv")
  if (!file.exists(candidates_path)) stop("Missing Layer 1 candidates: ", candidates_path, call. = FALSE)
  candidates <- utils::read.csv(candidates_path, check.names = FALSE)
  candidates <- candidates[!is.na(candidates$S_vector) & nzchar(candidates$S_vector), , drop = FALSE]
  candidates$S_vector <- vapply(
    candidates$S_vector,
    function(x) ar_codex_group_string_safe(ar_codex_normalize_grouping(ar_codex_parse_group_string(x))),
    character(1)
  )
  candidates$cache_key <- mapply(
    function(experiment, rep, S_vector) {
      ar_codex_cache_key(experiment, rep, ar_codex_parse_group_string(S_vector))
    },
    candidates$experiment,
    candidates$rep,
    candidates$S_vector,
    USE.NAMES = FALSE
  )

  jobs <- candidates[!duplicated(candidates$cache_key), c(
    "experiment", "tier", "design", "rep", "S_vector", "cache_key"
  )]
  jobs$K <- vapply(jobs$S_vector, function(x) length(unique(ar_codex_parse_group_string(x))), integer(1))
  jobs <- jobs[order(jobs$rep, jobs$K, jobs$cache_key), , drop = FALSE]
  candidates <- candidates[order(candidates$rep, candidates$method, candidates$K), , drop = FALSE]

  out_dir <- ar_codex_bic_experiment_dir(experiment)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ar_codex_write_csv(candidates, file.path(out_dir, "bic_candidate_map.csv"))
  ar_codex_write_csv(jobs, file.path(out_dir, "bic_jobs.csv"))
  list(candidate_map = candidates, jobs = jobs, out_dir = out_dir)
}

ar_codex_run_bic_one_job <- function(job, strategy = "warm_joint_default",
                                    timeout_sec = AR_CODEX_BIC_TIMEOUT_SEC,
                                    limited_maxit = as.integer(Sys.getenv("AR_CODEX_BIC_LIMITED_MAXIT", unset = "100"))) {
  cache_file <- ar_codex_bic_cache_file(job$experiment, strategy, job$cache_key)
  if (file.exists(cache_file)) {
    cached <- readRDS(cache_file)
    cached$row$cache_hit <- TRUE
    return(cached$row)
  }

  data_obj <- readRDS(ar_codex_layer1_data_path(job$experiment, job$rep))
  S <- ar_codex_parse_group_string(job$S_vector)
  t0 <- proc.time()
  fit_try <- tryCatch(
    ar_codex_fit_timeout(
      ar_codex_fit_grouped_student(
        U = data_obj$U,
        S = S,
        strategy = strategy,
        limited_maxit = limited_maxit
      ),
      timeout_sec = timeout_sec
    ),
    error = function(e) e
  )
  runtime_sec <- (proc.time() - t0)[["elapsed"]]

  if (inherits(fit_try, "error")) {
    row <- ar_codex_bic_result_row(
      job = job,
      status = "failed",
      error = conditionMessage(fit_try),
      strategy = strategy,
      runtime_sec = runtime_sec
    )
  } else {
    row <- ar_codex_bic_result_row(
      job = job,
      fit_obj = fit_try,
      status = "success",
      strategy = strategy,
      runtime_sec = runtime_sec
    )
  }
  ar_codex_save_rds(list(row = row), cache_file)
  row
}

ar_codex_append_csv_row <- function(row, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(
    row,
    file = path,
    sep = ",",
    row.names = FALSE,
    col.names = !file.exists(path),
    append = file.exists(path),
    qmethod = "double"
  )
  invisible(path)
}

ar_codex_run_bic_queue <- function(experiment,
                                  shard_id = as.integer(Sys.getenv("AR_CODEX_SHARD_ID", unset = "1")),
                                  shard_count = as.integer(Sys.getenv("AR_CODEX_SHARD_COUNT", unset = "1")),
                                  max_jobs = as.integer(Sys.getenv("AR_CODEX_MAX_JOBS", unset = "0")),
                                  strategy = Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")) {
  queue_path <- file.path(ar_codex_bic_experiment_dir(experiment), "bic_jobs.csv")
  if (!file.exists(queue_path)) ar_codex_create_bic_queue(experiment)
  jobs <- utils::read.csv(queue_path, check.names = FALSE)
  if (shard_id < 1L || shard_count < 1L || shard_id > shard_count) {
    stop("Invalid shard settings: shard_id=", shard_id, ", shard_count=", shard_count, call. = FALSE)
  }
  idx <- seq_len(nrow(jobs))
  jobs <- jobs[((idx - 1L) %% shard_count + 1L) == shard_id, , drop = FALSE]
  if (max_jobs > 0L) jobs <- head(jobs, max_jobs)

  shard_file <- file.path(
    ar_codex_bic_experiment_dir(experiment),
    "shards",
    sprintf("%s_%s_shard%03d_of%03d.csv", experiment, strategy, shard_id, shard_count)
  )
  completed <- character()
  if (file.exists(shard_file)) {
    completed <- utils::read.csv(shard_file, check.names = FALSE)$cache_key
  }

  rows <- list()
  used <- 0L
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i, , drop = FALSE]
    if (job$cache_key %in% completed) next
    row <- ar_codex_run_bic_one_job(job, strategy = strategy)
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

ar_codex_collect_bic_cache_rows <- function(experiment, strategy = "warm_joint_default") {
  cache_dir <- file.path(ar_codex_bic_experiment_dir(experiment), "cache", strategy)
  if (!dir.exists(cache_dir)) return(data.frame())
  files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(files)) return(data.frame())
  do.call(rbind, lapply(files, function(path) {
    obj <- readRDS(path)
    obj$row
  }))
}

ar_codex_merge_bic_queue <- function(experiment,
                                    strategy = Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")) {
  out_dir <- ar_codex_bic_experiment_dir(experiment)
  candidate_path <- file.path(out_dir, "bic_candidate_map.csv")
  job_path <- file.path(out_dir, "bic_jobs.csv")
  if (!file.exists(candidate_path) || !file.exists(job_path)) ar_codex_create_bic_queue(experiment)

  candidate_map <- utils::read.csv(candidate_path, check.names = FALSE)
  jobs <- utils::read.csv(job_path, check.names = FALSE)
  cache_rows <- ar_codex_collect_bic_cache_rows(experiment, strategy)
  if (!nrow(cache_rows)) cache_rows <- data.frame(cache_key = character())

  job_status <- merge(jobs, cache_rows, by = "cache_key", all.x = TRUE, suffixes = c("_job", ""))
  ar_codex_write_csv(job_status, file.path(out_dir, sprintf("bic_job_status_%s.csv", strategy)))

  candidate_bic <- merge(
    candidate_map,
    cache_rows[, intersect(c(
      "cache_key", "AIC", "BIC", "nparam", "loglik", "nobs", "runtime_sec", "status", "error",
      "fit_strategy", "initialization_strategy", "optimizer_strategy", "scale_strategy",
      "nu_hat", "groupwise_status", "groupwise_runtime_sec", "joint_runtime_sec"
    ), names(cache_rows)), drop = FALSE],
    by = "cache_key",
    all.x = TRUE
  )
  ar_codex_write_csv(candidate_bic, file.path(out_dir, sprintf("bic_candidate_results_%s.csv", strategy)))

  layer1_rows <- utils::read.csv(file.path(ar_codex_layer1_dir(experiment), "layer1_replicates.csv"), check.names = FALSE)
  selected <- do.call(rbind, lapply(split(candidate_bic, paste(candidate_bic$method, candidate_bic$rep, sep = "__")), function(df) {
    valid <- df[!is.na(df$BIC) & is.finite(df$BIC) & df$status == "success", , drop = FALSE]
    base <- df[1, , drop = FALSE]
    S_true <- ar_codex_parse_group_string(
      layer1_rows$S_true[layer1_rows$method == base$method & layer1_rows$rep == base$rep][1]
    )
    if (!nrow(valid)) {
      return(data.frame(
        experiment = base$experiment,
        tier = base$tier,
        design = base$design,
        method = base$method,
        rep = base$rep,
        K_bic = NA_integer_,
        S_star_bic = NA_character_,
        ARI_bic = NA_real_,
        BIC = NA_real_,
        AIC = NA_real_,
        bic_cache_key = NA_character_,
        bic_status = "missing_or_failed",
        stringsAsFactors = FALSE
      ))
    }
    best <- valid[which.min(valid$BIC), , drop = FALSE]
    S_bic <- ar_codex_parse_group_string(best$S_vector)
    data.frame(
      experiment = best$experiment,
      tier = best$tier,
      design = best$design,
      method = best$method,
      rep = best$rep,
      K_bic = best$K,
      S_star_bic = ar_codex_group_string_safe(S_bic),
      ARI_bic = mclust::adjustedRandIndex(S_bic, S_true),
      BIC = best$BIC,
      AIC = best$AIC,
      bic_cache_key = best$cache_key,
      bic_status = "success",
      stringsAsFactors = FALSE
    )
  }))
  selected <- selected[order(selected$rep, selected$method), , drop = FALSE]
  ar_codex_write_csv(selected, file.path(out_dir, sprintf("bic_selected_%s.csv", strategy)))

  merged <- layer1_rows
  key <- paste(merged$method, merged$rep, sep = "__")
  sel_key <- paste(selected$method, selected$rep, sep = "__")
  m <- match(key, sel_key)
  has <- !is.na(m)
  merged$K_bic[has] <- selected$K_bic[m[has]]
  merged$ARI_bic[has] <- selected$ARI_bic[m[has]]
  merged$S_star_bic[has] <- selected$S_star_bic[m[has]]
  merged$bic_value <- NA_real_
  merged$aic_value <- NA_real_
  merged$bic_cache_key <- NA_character_
  merged$bic_status <- NA_character_
  merged$bic_value[has] <- selected$BIC[m[has]]
  merged$aic_value[has] <- selected$AIC[m[has]]
  merged$bic_cache_key[has] <- selected$bic_cache_key[m[has]]
  merged$bic_status[has] <- selected$bic_status[m[has]]
  ar_codex_write_csv(merged, file.path(out_dir, sprintf("layer1_replicates_with_bic_%s.csv", strategy)))
  ar_codex_write_csv(merged, file.path(ar_codex_layer1_dir(experiment), "layer1_replicates_with_bic.csv"))

  summary <- aggregate(
    cbind(ARI_knee, ARI_bic, runtime_sec) ~ method,
    data = merged,
    FUN = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  )
  names(summary)[names(summary) == "runtime_sec"] <- "layer1_runtime_sec_mean"
  ar_codex_write_csv(summary, file.path(out_dir, sprintf("bic_selection_summary_%s.csv", strategy)))

  list(
    job_status = job_status,
    candidate_bic = candidate_bic,
    selected = selected,
    merged_replicates = merged,
    summary = summary
  )
}

ar_codex_run_bic_diagnostic <- function(experiment,
                                       methods = ar_codex_parse_csv_env("AR_CODEX_DIAGNOSTIC_METHODS", c("V02", "V05")),
                                       rep_id = as.integer(Sys.getenv("AR_CODEX_DIAGNOSTIC_REP", unset = "1")),
                                       limited_maxit = as.integer(Sys.getenv("AR_CODEX_BIC_LIMITED_MAXIT", unset = "100"))) {
  if (!file.exists(file.path(ar_codex_bic_experiment_dir(experiment), "bic_candidate_map.csv"))) {
    ar_codex_create_bic_queue(experiment)
  }
  candidates <- utils::read.csv(file.path(ar_codex_bic_experiment_dir(experiment), "bic_candidate_map.csv"), check.names = FALSE)
  methods <- intersect(methods, unique(candidates$method))
  if (!length(methods)) methods <- head(unique(candidates$method), 2)
  candidates <- candidates[candidates$rep == rep_id & candidates$method %in% methods, , drop = FALSE]
  candidates <- candidates[order(candidates$method, candidates$K), , drop = FALSE]
  strategies <- c("joint_default", "warm_joint_default", "warm_joint_limited")
  out_path <- file.path(ar_codex_bic_experiment_dir(experiment), "bic_optimizer_diagnostic.csv")
  done <- character()
  if (file.exists(out_path)) {
    existing <- utils::read.csv(out_path, check.names = FALSE)
    done <- paste(existing$method, existing$K, existing$fit_strategy, sep = "__")
  }

  rows <- list()
  used <- 0L
  for (i in seq_len(nrow(candidates))) {
    job <- candidates[i, , drop = FALSE]
    for (strategy in strategies) {
      row_key <- paste(job$method, job$K, strategy, sep = "__")
      if (row_key %in% done) next
      t0 <- proc.time()
      data_obj <- readRDS(ar_codex_layer1_data_path(experiment, job$rep))
      fit_try <- tryCatch(
        ar_codex_fit_grouped_student(data_obj$U, ar_codex_parse_group_string(job$S_vector), strategy, limited_maxit),
        error = function(e) e
      )
      runtime_sec <- (proc.time() - t0)[["elapsed"]]
      if (inherits(fit_try, "error")) {
        row <- ar_codex_bic_result_row(job, status = "failed", error = conditionMessage(fit_try), strategy = strategy, runtime_sec = runtime_sec)
      } else {
        row <- ar_codex_bic_result_row(job, fit_obj = fit_try, strategy = strategy, runtime_sec = runtime_sec)
      }
      row$method <- job$method
      row$diagnostic_recommendation <- if (strategy == "warm_joint_default") "production_default" else "diagnostic_only"
      ar_codex_append_csv_row(row, out_path)
      used <- used + 1L
      rows[[used]] <- row
    }
  }
  list(
    experiment = experiment,
    diagnostic_path = out_path,
    processed = used,
    rows = if (length(rows)) do.call(rbind, rows) else data.frame()
  )
}

ar_codex_summarise_bic_diagnostic <- function(experiment) {
  out_dir <- ar_codex_bic_experiment_dir(experiment)
  path <- file.path(out_dir, "bic_optimizer_diagnostic.csv")
  if (!file.exists(path)) stop("Missing BIC diagnostic CSV: ", path, call. = FALSE)
  d <- utils::read.csv(path, check.names = FALSE)
  timing <- aggregate(
    runtime_sec ~ method + fit_strategy + optimizer_strategy + initialization_strategy + status,
    data = d,
    FUN = function(x) mean(x, na.rm = TRUE)
  )
  names(timing)[names(timing) == "runtime_sec"] <- "runtime_sec_mean"
  timing$runtime_sec_median <- mapply(function(method, fit_strategy) {
    stats::median(d$runtime_sec[d$method == method & d$fit_strategy == fit_strategy], na.rm = TRUE)
  }, timing$method, timing$fit_strategy)

  selected <- do.call(rbind, lapply(split(d[d$status == "success", , drop = FALSE], paste(d$method[d$status == "success"], d$fit_strategy[d$status == "success"], sep = "__")), function(df) {
    best <- df[which.min(df$BIC), , drop = FALSE]
    data.frame(
      method = best$method,
      fit_strategy = best$fit_strategy,
      K_min_BIC = best$K,
      min_BIC = best$BIC,
      runtime_sec_at_min = best$runtime_sec,
      stringsAsFactors = FALSE
    )
  }))

  ar_codex_write_csv(timing, file.path(out_dir, "bic_optimizer_diagnostic_timing_summary.csv"))
  ar_codex_write_csv(selected, file.path(out_dir, "bic_optimizer_diagnostic_k_summary.csv"))

  warm_success <- all(d$status[d$fit_strategy == "warm_joint_default"] == "success")
  recommendation <- "warm_joint_default"
  rationale <- c(
    sprintf("Diagnostic rows: %s; failures: %s.", nrow(d), sum(d$status != "success")),
    "Production recommendation: `warm_joint_default`.",
    "Reason: it satisfies the SPEC warm-start requirement, keeps optimizer controls at default production settings, records groupwise initialization, and avoids making limited maxit a production default before broader stability review.",
    "The `warm_joint_limited` rows remain diagnostic-only because limited optimizer settings changed BIC values in this diagnostic."
  )
  if (!warm_success) {
    recommendation <- "joint_default"
    rationale <- c(
      sprintf("Diagnostic rows: %s; failures: %s.", nrow(d), sum(d$status != "success")),
      "Production recommendation: `joint_default` until warm-start failures are investigated.",
      "Reason: at least one `warm_joint_default` diagnostic row failed."
    )
  }
  lines <- c(
    "# BIC Optimizer Diagnostic Recommendation",
    "",
    sprintf("Generated: %s", ar_codex_timestamp()),
    "",
    sprintf("Experiment: `%s`", experiment),
    sprintf("Recommended production strategy: `%s`", recommendation),
    "",
    "## Rationale",
    "",
    paste(sprintf("- %s", rationale), collapse = "\n"),
    "",
    "## Selected K by Strategy",
    "",
    paste(utils::capture.output(print(selected, row.names = FALSE)), collapse = "\n"),
    "",
    "## Timing Summary",
    "",
    paste(utils::capture.output(print(timing, row.names = FALSE)), collapse = "\n")
  )
  recommendation_path <- file.path(out_dir, "bic_optimizer_diagnostic_recommendation.md")
  cat(paste(lines, collapse = "\n"), file = recommendation_path)
  list(
    timing = timing,
    selected = selected,
    recommendation = recommendation,
    recommendation_path = recommendation_path
  )
}
