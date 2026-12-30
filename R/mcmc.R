# JAGS 5.0.3 / rjags 5-6 / runjags / coda MCMC execution with CAS caching & cooperative cancellation.

.JAGS_MIN_VERSION <- "4.3.0"
.JAGS_CHUNK_SIZE  <- 500L

.jags_find_cli_binary <- function() {
  found <- unname(Sys.which("jags"))
  if (nzchar(found) && file.exists(found)) return(found)
  fallback <- "/home/sp42/JAGS_INSTALL_5/bin/jags"
  if (file.exists(fallback)) return(fallback)
  ""
}

.jags_ensure_runtime <- function() {
  if (!requireNamespace("rjags", quietly = TRUE)) {
    return(list(ok = FALSE, error = "The 'rjags' package could not be loaded."))
  }
  ver <- tryCatch(as.character(rjags::jags.version()), error = function(e) "")
  if (!nzchar(ver)) {
    return(list(ok = FALSE, error = "Unable to query JAGS version via rjags::jags.version()."))
  }
  if (utils::compareVersion(ver, .JAGS_MIN_VERSION) < 0L) {
    return(list(
      ok    = FALSE,
      error = sprintf("Expected JAGS version >= %s, but found %s.", .JAGS_MIN_VERSION, ver)
    ))
  }
  mod_err <- tryCatch({
    loaded <- rjags::list.modules()
    for (m in c("glm", "dic")) {
      if (!(m %in% loaded)) {
        rjags::load.module(m, quiet = TRUE)
      }
    }
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(mod_err)) {
    return(list(
      ok    = FALSE,
      error = sprintf("Failed to load JAGS modules 'glm' and 'dic': %s", mod_err)
    ))
  }
  list(ok = TRUE, version = ver)
}

# Build per-chain init lists, injecting deterministic JAGS RNG seeds when `set_seed = TRUE`.
.jags_prepare_inits <- function(user_inits, chains, set_seed) {
  chains <- as.integer(chains)
  if (!isTRUE(set_seed)) {
    return(user_inits)
  }
  rng_name <- "base::Wichmann-Hill"
  out <- vector("list", chains)
  for (i in seq_len(chains)) {
    entry <- if (!is.null(user_inits) && length(user_inits) >= i && is.list(user_inits[[i]])) {
      user_inits[[i]]
    } else {
      list()
    }
    if (is.null(entry[[".RNG.name"]])) {
      entry[[".RNG.name"]] <- rng_name
    }
    if (is.null(entry[[".RNG.seed"]])) {
      entry[[".RNG.seed"]] <- as.integer(floor(stats::runif(1L, 1.0, 2147483647.0)))
    }
    out[[i]] <- entry
  }
  out
}

# Compile a JAGS model directly from an in-memory textConnection (zero host temp files)
# and run chunked adaptation with cooperative cancellation checkpoints.
.jags_compile_and_adapt <- function(model_text, dat_list, inits, chains, burnin) {
  jaspNg::jasp_check_cancelled()
  con <- textConnection(model_text, open = "r", local = TRUE)
  on.exit(try(close(con), silent = TRUE), add = TRUE)

  jm_args <- list(
    file     = con,
    n.chains = as.integer(chains),
    n.adapt  = 0L,
    quiet    = TRUE
  )
  if (!is.null(dat_list) && length(dat_list) > 0L) {
    jm_args$data <- dat_list
  }
  if (!is.null(inits)) {
    jm_args$inits <- inits
  }
  # JAGS 5 / rjags 5-6 supports n.threads; pin to 1 thread for sandbox safety & deterministic memory usage.
  if ("n.threads" %in% names(formals(rjags::jags.model))) {
    jm_args$n.threads <- 1L
  }

  model <- do.call(rjags::jags.model, jm_args)

  rem <- as.integer(burnin)
  while (rem > 0L) {
    jaspNg::jasp_check_cancelled()
    step_n <- min(rem, .JAGS_CHUNK_SIZE)
    rem <- rem - step_n
    rjags::adapt(
      object         = model,
      n.iter         = step_n,
      by             = 0L,
      progress.bar   = "none",
      end.adaptation = (rem == 0L)
    )
  }
  jaspNg::jasp_check_cancelled()
  model
}

# Chunked coda.samples with cooperative cancellation that stays bit-for-bit identical to a single call.
.jags_sample_chunked <- function(model, variable_names, n_iter, thin) {
  n_iter <- as.integer(n_iter)
  thin <- max(1L, as.integer(thin))
  chunk_base <- max(thin, as.integer(.JAGS_CHUNK_SIZE))
  if (chunk_base > thin) {
    chunk_base <- chunk_base - (chunk_base %% thin)
  }

  chunks <- list()
  rem <- n_iter
  while (rem > 0L) {
    jaspNg::jasp_check_cancelled()
    step_n <- min(rem, chunk_base)
    if (rem > step_n && step_n >= thin) {
      step_n <- step_n - (step_n %% thin)
    }
    res_chunk <- rjags::coda.samples(
      model          = model,
      variable.names = variable_names,
      n.iter         = step_n,
      thin           = thin,
      by             = 0L,
      progress.bar   = "none"
    )
    chunks[[length(chunks) + 1L]] <- res_chunk
    rem <- rem - step_n
  }
  jaspNg::jasp_check_cancelled()

  if (length(chunks) == 1L) {
    return(chunks[[1L]])
  }

  n_chains <- length(chunks[[1L]])
  coda::mcmc.list(lapply(seq_len(n_chains), function(ci) {
    mats <- lapply(chunks, function(ch) {
      m <- as.matrix(ch[[ci]])
      if (is.null(colnames(m))) {
        colnames(m) <- coda::varnames(ch)
      }
      m
    })
    comb <- do.call(rbind, mats)
    coda::mcmc(comb, start = thin, thin = thin)
  }))
}

.jags_compute_rhat <- function(samples_mcmc_list) {
  if (length(samples_mcmc_list) < 2L) {
    return(list(ok = FALSE, single_chain = TRUE, psrf = NULL, mpsrf = NULL, mpsrf_success = FALSE))
  }
  res <- tryCatch(coda::gelman.diag(samples_mcmc_list, autoburnin = FALSE), error = function(e) e)
  if (!inherits(res, "error") && is.list(res) && is.matrix(res$psrf)) {
    mpsrf_val <- res$mpsrf
    mpsrf_ok <- !is.null(mpsrf_val) && length(mpsrf_val) == 1L && is.finite(mpsrf_val)
    return(list(
      ok            = TRUE,
      single_chain  = FALSE,
      psrf          = res$psrf,
      mpsrf         = if (mpsrf_ok) as.numeric(mpsrf_val) else NULL,
      mpsrf_success = mpsrf_ok
    ))
  }
  res2 <- tryCatch(
    coda::gelman.diag(samples_mcmc_list, multivariate = FALSE, autoburnin = FALSE),
    error = function(e) e
  )
  if (!inherits(res2, "error") && is.list(res2) && is.matrix(res2$psrf)) {
    return(list(
      ok            = TRUE,
      single_chain  = FALSE,
      psrf          = res2$psrf,
      mpsrf         = NULL,
      mpsrf_success = FALSE
    ))
  }
  list(ok = FALSE, single_chain = FALSE, psrf = NULL, mpsrf = NULL, mpsrf_success = FALSE)
}

# Build dataset environment & JAGS data list from a projected `jasp_dataset_view` (or NULL).
.jags_build_data_env <- function(view, used_cols, alias_map, col_lookup, model_text = NULL) {
  dat_list <- list()
  eval_env_list <- list()
  if (!is.null(view) && length(used_cols) > 0L) {
    df <- view$to_data_frame()
    for (tok in used_cols) {
      if (!(tok %in% names(df))) next
      vec <- .jags_convert_column(df[[tok]])
      safe <- unname(alias_map$to_safe[[tok]])
      dat_list[[safe]] <- vec
      eval_env_list[[safe]] <- vec
      aliases <- col_lookup$aliases_by_token[[tok]] %||% c(tok, unname(col_lookup$display_by_token[[tok]]))
      for (al in unique(aliases)) {
        if (!is.null(al) && !is.na(al) && nzchar(al)) {
          eval_env_list[[al]] <- vec
        }
      }
    }
  }
  # Keep only dataset variables referenced in the rewritten model for JAGS data (avoid unused-variable warnings)
  if (!is.null(model_text) && length(dat_list) > 0L) {
    used_in_model <- .jags_scan_free_tokens(model_text, names(dat_list))$found
    dat_list <- dat_list[intersect(names(dat_list), used_in_model)]
  }
  list(dat_list = dat_list, eval_env_list = eval_env_list)
}

# Core pure-R MCMC execution returning only CAS-serializable objects (no externalptr!).
.run_jags_mcmc_impl <- function(view, model_text, model_orig, used_cols, alias_map, col_lookup,
                                user_data_kv, init_kv, params_to_save,
                                samples, burnin, thinning, chains, set_seed, seed) {
  rt <- .jags_ensure_runtime()
  if (!isTRUE(rt$ok)) {
    return(list(ok = FALSE, error = rt$error))
  }

  data_bundle <- .jags_build_data_env(view, used_cols, alias_map, col_lookup, model_text = model_text)
  dat_list <- data_bundle$dat_list
  eval_env_list <- data_bundle$eval_env_list

  # Evaluate userData and initialValues inside optional seed scope so R-code inits (e.g. rnorm(1)) are reproducible
  run_res <- jaspNg::jasp_with_optional_seed(set_seed, seed, {
    ud_eval <- .jags_eval_user_code(
      user_data_kv, type = "data", chains = 1L,
      dat_env_list = eval_env_list, alias_map = alias_map, col_lookup = col_lookup
    )
    if (!isTRUE(ud_eval$ok)) {
      return(list(ok = FALSE, error = .jags_format_error(ud_eval$error, "", alias_map, col_lookup$display_by_token)))
    }
    user_data_vals <- ud_eval$value

    # Check collision between dataset columns and userData names
    if (!is.null(user_data_vals) && length(used_cols) > 0L) {
      ds_names_check <- unique(c(
        used_cols,
        unname(col_lookup$display_by_token[used_cols]),
        unname(alias_map$to_safe[used_cols])
      ))
      common <- intersect(names(user_data_vals), ds_names_check)
      if (length(common) > 0L) {
        return(list(
          ok    = FALSE,
          error = sprintf(
            "The following names appeared both in the data set and in the user specified data:\n%s",
            paste(jaspNg::jasp_decode_aliases(common, alias_map, data = col_lookup$display_by_token), collapse = ", ")
          )
        ))
      }
    }

    # Extend eval_env_list with userData so initialValues can reference userData constants (e.g. N)
    init_env_list <- c(eval_env_list, user_data_vals %||% list())
    init_eval <- .jags_eval_user_code(
      init_kv, type = "initial values", chains = chains,
      dat_env_list = init_env_list, alias_map = alias_map, col_lookup = col_lookup
    )
    if (!isTRUE(init_eval$ok)) {
      return(list(ok = FALSE, error = .jags_format_error(init_eval$error, "", alias_map, col_lookup$display_by_token)))
    }

    full_dat_list <- c(dat_list, user_data_vals %||% list())
    inits <- .jags_prepare_inits(init_eval$value, chains = chains, set_seed = set_seed)

    err_caught <- NULL
    sample_out <- tryCatch({
      model <- .jags_compile_and_adapt(
        model_text = model_text,
        dat_list   = full_dat_list,
        inits      = inits,
        chains     = chains,
        burnin     = burnin
      )

      obs_nodes <- tryCatch(rjags::observed.stochastic.nodes(model), error = function(e) character(0))
      has_obs <- length(obs_nodes) > 0L

      monitor_vars <- as.character(params_to_save)
      monitor_vars <- unique(monitor_vars[!is.na(monitor_vars) & nzchar(monitor_vars)])
      if (has_obs && !("deviance" %in% monitor_vars)) {
        monitor_vars <- c("deviance", monitor_vars)
      }

      coda_draws <- .jags_sample_chunked(
        model          = model,
        variable_names = monitor_vars,
        n_iter         = samples,
        thin           = thinning
      )

      sm <- summary(coda_draws, quantiles = c(0.025, 0.5, 0.975))
      neff <- coda::effectiveSize(coda_draws)

      # Normalize 1-parameter vector summaries to 1-row matrices
      p_names <- coda::varnames(coda_draws)
      if (!is.matrix(sm$statistics)) {
        sm$statistics <- matrix(
          sm$statistics, nrow = 1L,
          dimnames = list(p_names, names(sm$statistics))
        )
        sm$quantiles <- matrix(
          sm$quantiles, nrow = 1L,
          dimnames = list(p_names, names(sm$quantiles))
        )
      }
      summary_mat <- cbind(sm$statistics, sm$quantiles, neff = as.numeric(neff[rownames(sm$statistics)]))

      # Build base-name -> expanded element names map (e.g. "mu" -> c("mu[1]", "mu[2]"))
      all_p <- rownames(sm$statistics)
      params_map <- stats::setNames(vector("list", length(monitor_vars)), monitor_vars)
      for (p in monitor_vars) {
        idx <- (all_p == p) | startsWith(all_p, paste0(p, "["))
        if (any(idx)) params_map[[p]] <- all_p[idx]
      }

      rhat_info <- .jags_compute_rhat(coda_draws)

      # Store chains as clean plain numeric matrices (100% qs2 CAS-serializable, fast column indexing)
      chain_mats <- lapply(seq_along(coda_draws), function(ci) {
        m <- as.matrix(coda_draws[[ci]])
        if (is.null(colnames(m))) colnames(m) <- all_p
        m
      })

      list(
        ok                 = TRUE,
        jags_version       = rt$version,
        chains             = chain_mats,
        n_chains           = length(chain_mats),
        n_iter_kept        = nrow(chain_mats[[1L]]),
        summary_mat        = summary_mat,
        rhat               = rhat_info,
        params_map         = params_map,
        all_params         = all_p,
        has_observed_nodes = has_obs,
        has_dataset_data   = length(dat_list) > 0L,
        has_user_data      = !is.null(user_data_vals) && length(user_data_vals) > 0L
      )
    }, error = function(e) {
      err_caught <<- e
      NULL
    })

    if (!is.null(err_caught)) {
      return(list(
        ok    = FALSE,
        error = .jags_format_error(err_caught, model_orig, alias_map, col_lookup$display_by_token)
      ))
    }
    sample_out
  })

  run_res
}

# Seeded MCMC step: always cached in CAS so toggling summary/plot/custom-inference options is instant!
run_jags_mcmc_seeded <- jaspNg::jasp_step(cache = "always") %jasp%
  function(view, model_text, model_orig, used_cols, alias_map, col_lookup,
           user_data_kv, init_kv, params_to_save,
           samples, burnin, thinning, chains, seed) {
    .run_jags_mcmc_impl(
      view           = view,
      model_text     = model_text,
      model_orig     = model_orig,
      used_cols      = used_cols,
      alias_map      = alias_map,
      col_lookup     = col_lookup,
      user_data_kv   = user_data_kv,
      init_kv        = init_kv,
      params_to_save = params_to_save,
      samples        = samples,
      burnin         = burnin,
      thinning       = thinning,
      chains         = chains,
      set_seed       = TRUE,
      seed           = seed
    )
  }

# Unseeded MCMC step: never cached so unseeded runs draw fresh MCMC samples every time!
run_jags_mcmc_unseeded <- jaspNg::jasp_step(cache = "never") %jasp%
  function(view, model_text, model_orig, used_cols, alias_map, col_lookup,
           user_data_kv, init_kv, params_to_save,
           samples, burnin, thinning, chains) {
    .run_jags_mcmc_impl(
      view           = view,
      model_text     = model_text,
      model_orig     = model_orig,
      used_cols      = used_cols,
      alias_map      = alias_map,
      col_lookup     = col_lookup,
      user_data_kv   = user_data_kv,
      init_kv        = init_kv,
      params_to_save = params_to_save,
      samples        = samples,
      burnin         = burnin,
      thinning       = thinning,
      chains         = chains,
      set_seed       = FALSE,
      seed           = NULL
    )
  }

# Dedicated DIC calculation via `rjags::dic.samples()` (runs only when `deviance = TRUE`, chains >= 2, and observed nodes exist).
.run_jags_dic_impl <- function(view, model_text, used_cols, alias_map, col_lookup,
                               user_data_kv, init_kv, samples, burnin, thinning, chains,
                               set_seed, seed) {
  rt <- .jags_ensure_runtime()
  if (!isTRUE(rt$ok)) return(list(ok = FALSE, error = rt$error))
  if (as.integer(chains) < 2L) {
    return(list(ok = FALSE, error = "Penalized deviance (DIC) requires at least 2 MCMC chains."))
  }

  data_bundle <- .jags_build_data_env(view, used_cols, alias_map, col_lookup, model_text = model_text)
  dat_list <- data_bundle$dat_list
  eval_env_list <- data_bundle$eval_env_list

  jaspNg::jasp_with_optional_seed(set_seed, seed, {
    ud_eval <- .jags_eval_user_code(
      user_data_kv, type = "data", chains = 1L,
      dat_env_list = eval_env_list, alias_map = alias_map, col_lookup = col_lookup
    )
    if (!isTRUE(ud_eval$ok)) return(list(ok = FALSE, error = ud_eval$error))
    user_data_vals <- ud_eval$value

    init_env_list <- c(eval_env_list, user_data_vals %||% list())
    init_eval <- .jags_eval_user_code(
      init_kv, type = "initial values", chains = chains,
      dat_env_list = init_env_list, alias_map = alias_map, col_lookup = col_lookup
    )
    if (!isTRUE(init_eval$ok)) return(list(ok = FALSE, error = init_eval$error))

    full_dat_list <- c(dat_list, user_data_vals %||% list())
    inits <- .jags_prepare_inits(init_eval$value, chains = chains, set_seed = set_seed)

    tryCatch({
      model <- .jags_compile_and_adapt(
        model_text = model_text,
        dat_list   = full_dat_list,
        inits      = inits,
        chains     = chains,
        burnin     = burnin
      )
      jaspNg::jasp_check_cancelled()
      dic_obj <- rjags::dic.samples(
        model        = model,
        n.iter       = as.integer(samples),
        thin         = max(1L, as.integer(thinning)),
        type         = "pD",
        progress.bar = "none"
      )
      jaspNg::jasp_check_cancelled()
      mean_dev <- sum(as.numeric(dic_obj$deviance), na.rm = TRUE)
      penalty  <- sum(as.numeric(dic_obj$penalty), na.rm = TRUE)
      list(
        ok            = TRUE,
        mean_deviance = mean_dev,
        penalty       = penalty,
        dic           = mean_dev + penalty,
        jags_version  = rt$version
      )
    }, error = function(e) {
      list(ok = FALSE, error = conditionMessage(e))
    })
  })
}

run_jags_dic_seeded <- jaspNg::jasp_step(cache = "always") %jasp%
  function(view, model_text, used_cols, alias_map, col_lookup,
           user_data_kv, init_kv, samples, burnin, thinning, chains, seed) {
    .run_jags_dic_impl(
      view         = view,
      model_text   = model_text,
      used_cols    = used_cols,
      alias_map    = alias_map,
      col_lookup   = col_lookup,
      user_data_kv = user_data_kv,
      init_kv      = init_kv,
      samples      = samples,
      burnin       = burnin,
      thinning     = thinning,
      chains       = chains,
      set_seed     = TRUE,
      seed         = seed
    )
  }

run_jags_dic_unseeded <- jaspNg::jasp_step(cache = "never") %jasp%
  function(view, model_text, used_cols, alias_map, col_lookup,
           user_data_kv, init_kv, samples, burnin, thinning, chains) {
    .run_jags_dic_impl(
      view         = view,
      model_text   = model_text,
      used_cols    = used_cols,
      alias_map    = alias_map,
      col_lookup   = col_lookup,
      user_data_kv = user_data_kv,
      init_kv      = init_kv,
      samples      = samples,
      burnin       = burnin,
      thinning     = thinning,
      chains       = chains,
      set_seed     = FALSE,
      seed         = NULL
    )
  }
