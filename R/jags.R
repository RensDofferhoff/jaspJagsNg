# Main `JAGS` analysis entrypoint for NEO JASP R NG (`jaspJagsNg`).

.jags_add_section <- function(report, id, title, builder_fn, collapsed_by_default = FALSE) {
  sub <- jaspNg::jasp_report(output_dir = report$.default_output_dir)
  builder_fn(sub)
  if (length(sub$.nodes) > 0L) {
    report$section(
      id                   = jaspNg::jasp_slug_id(id),
      title                = title,
      children             = sub$.nodes,
      collapsed_by_default = isTRUE(collapsed_by_default)
    )
  }
  invisible(NULL)
}

.jags_fmt_pct <- function(ci) {
  format(100.0 * as.numeric(ci)[1L], digits = 4L, drop0trailing = TRUE)
}

.jags_summary_columns <- function() {
  list(
    jaspNg::jasp_col("parameter",  "Parameter",             "string"),
    jaspNg::jasp_col("mean",       "Mean",                  "number", overtitle = "Posterior"),
    jaspNg::jasp_col("median",     "Median",                "number", overtitle = "Posterior"),
    jaspNg::jasp_col("sd",         "SD",                    "number", overtitle = "Posterior"),
    jaspNg::jasp_col("ci_lower",   "Lower",                 "number", overtitle = "95% Credible Interval"),
    jaspNg::jasp_col("ci_upper",   "Upper",                 "number", overtitle = "95% Credible Interval"),
    jaspNg::jasp_col("rhat_point", "Point est.",            "number", overtitle = "Rhat"),
    jaspNg::jasp_col("rhat_upper", "Upper CI",              "number", overtitle = "Rhat"),
    jaspNg::jasp_col("neff",       "Effective Sample Size", "int")
  )
}

#' JAGS Bayesian Graphical Modeling analysis (NEO R NG SDK).
#' @export
JAGS <- jaspNg::jasp_analysis(
  "JAGS",
  options    = JAGSOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  col_lookup <- .jags_dataset_col_lookup(data)
  model_info <- .jags_parse_model_option(opts$model, col_lookup)

  if (isTRUE(model_info$is_empty)) {
    report$table(id = "mcmc_summary", title = "MCMC Summary", columns = .jags_summary_columns(), rows = list())
    return(report)
  }

  # Validate parameter monitoring selections (matching Classic jaspJags semantics)
  manual_monitor <- identical(opts$results_for, "selectedParameters")
  params_monitored <- if (manual_monitor) opts$monitored_parameters else opts$monitored_parameters_shown
  params_shown <- opts$monitored_parameters_shown
  n_avail <- length(model_info$parameters)

  monitor_warning <- if (n_avail > 0L) {
    if (manual_monitor && length(params_monitored) == 0L) "Please specify which parameters to monitor!"
    else if (length(params_shown) == 0L) "Please specify which parameters to show output for!"
    else NULL
  } else if (length(params_monitored) == 0L || length(params_shown) == 0L) {
    "Please specify which parameters to show output for!"
  } else NULL

  if (!is.null(monitor_warning)) {
    report$table(
      id = "mcmc_summary", title = "MCMC Summary",
      columns = .jags_summary_columns(), rows = list(), footnotes = c(monitor_warning)
    )
    return(report)
  }

  # Parse userData and initialValues & find all referenced dataset columns (projected Arrow read!)
  user_data_kv <- .jags_parse_kv_table(opts$user_data)
  init_kv <- .jags_parse_kv_table(opts$initial_values)
  used_cols <- unique(c(model_info$model_cols, .jags_find_code_columns(list(user_data_kv, init_kv), col_lookup)))
  used_cols <- used_cols[used_cols %in% col_lookup$tokens]

  alias_map <- jaspNg::jasp_alias_map(used_cols, prefix = "jasp_col_")
  rewritten_model <- .jags_rewrite_model_aliases(model_info$model_text, alias_map, col_lookup)
  view <- if (!is.null(data) && length(used_cols) > 0L) data$select(used_cols) else NULL

  eff_thinning <- max(1L, min(as.integer(opts$thinning), max(1L, as.integer(floor(opts$samples / 2L)))))

  # Execute MCMC: seeded uses CAS ("always"), unseeded runs fresh ("never")
  mcmc_args <- list(
    view = view, model_text = rewritten_model, model_orig = model_info$model_orig,
    used_cols = used_cols, alias_map = alias_map, col_lookup = col_lookup,
    user_data_kv = user_data_kv, init_kv = init_kv, params_to_save = params_monitored,
    samples = opts$samples, burnin = opts$burnin, thinning = eff_thinning, chains = opts$chains
  )
  mcmc_res <- if (isTRUE(opts$set_seed)) {
    do.call(run_jags_mcmc_seeded, c(mcmc_args, list(seed = opts$seed)))
  } else {
    do.call(run_jags_mcmc_unseeded, mcmc_args)
  }

  if (!isTRUE(mcmc_res$ok)) {
    report$callout(
      id = "jags_model_error", content = .jags_format_error(mcmc_res$error, "", alias_map, data),
      level = "error", title = "JAGS Model Error"
    )
    report$table(id = "mcmc_summary", title = "MCMC Summary", columns = .jags_summary_columns(), rows = list())
    return(report)
  }

  # Optional DIC step (runs ONLY when deviance=TRUE, chains >= 2, and observed nodes exist)
  dic_res <- NULL
  if (isTRUE(opts$deviance) && isTRUE(mcmc_res$has_observed_nodes) && mcmc_res$n_chains >= 2L) {
    dic_args <- mcmc_args[setdiff(names(mcmc_args), c("model_orig", "params_to_save"))]
    dic_res <- if (isTRUE(opts$set_seed)) {
      do.call(run_jags_dic_seeded, c(dic_args, list(seed = opts$seed)))
    } else {
      do.call(run_jags_dic_unseeded, dic_args)
    }
  }

  # Strict base-name filtering via `jb_extract_draws_array(draws, pars = ...)` (`pi` never matches `pi.hat`!)
  show_bases <- as.character(params_shown)
  if (isTRUE(opts$deviance) && isTRUE(mcmc_res$has_observed_nodes)) {
    show_bases <- unique(c("deviance", show_bases))
  }
  shown_draws <- tryCatch(
    jaspBayesNg::jb_extract_draws_array(mcmc_res$draws, pars = show_bases),
    error = function(e) NULL
  )
  shown_expanded <- if (!is.null(shown_draws)) dimnames(shown_draws)[[3L]] else character(0)

  # ── 1. Main MCMC Summary Table ─────────────────────────────────────────────
  total_draws <- as.integer(mcmc_res$n_iter_kept) * as.integer(mcmc_res$n_chains)
  footnotes <- c(sprintf("Output based on %d MCMC draws.", total_draws))

  if (!isTRUE(mcmc_res$has_observed_nodes) && !isTRUE(mcmc_res$has_dataset_data) && !isTRUE(mcmc_res$has_user_data)) {
    footnotes <- c(footnotes, "No data was supplied, everything was sampled from the priors!")
  }
  if (isTRUE(opts$deviance) && !isTRUE(mcmc_res$has_observed_nodes)) {
    footnotes <- c(footnotes, "Deviance cannot be computed without data.")
  } else if (isTRUE(opts$deviance) && isTRUE(mcmc_res$has_observed_nodes) && mcmc_res$n_chains < 2L) {
    footnotes <- c(footnotes, "Penalized deviance (DIC) requires at least 2 MCMC chains.")
  }

  rhat_info <- mcmc_res$rhat
  if (mcmc_res$n_chains < 2L) {
    footnotes <- c(
      footnotes,
      "Rhat statistic cannot be computed for only one chain. It is strongly recommended to run more than one chain to assess MCMC convergence."
    )
  } else if (!isTRUE(rhat_info$ok)) {
    footnotes <- c(
      footnotes,
      "Failed to compute the Rhat statistic. This is expected if the model contains discrete parameters."
    )
  } else if (nrow(rhat_info$psrf) >= 2L) {
    footnotes <- c(
      footnotes,
      if (isTRUE(rhat_info$mpsrf_success) && !is.null(rhat_info$mpsrf)) {
        sprintf("The multivariate potential scale reduction factor is estimated at %.3f.", rhat_info$mpsrf)
      } else {
        "The multivariate potential scale reduction factor could not be computed. This could indicate convergence issues; carefully examine the trace plots and R-hat estimates."
      }
    )
  }

  sm <- mcmc_res$summary_df
  summary_rows <- lapply(shown_expanded, function(p) {
    has_rh <- isTRUE(rhat_info$ok) && !is.null(rhat_info$psrf) && (p %in% rownames(rhat_info$psrf))
    list(
      parameter  = p,
      mean       = jaspNg::jasp_cell_num(sm[p, "mean"]),
      median     = jaspNg::jasp_cell_num(sm[p, "median"]),
      sd         = jaspNg::jasp_cell_num(sm[p, "sd"]),
      ci_lower   = jaspNg::jasp_cell_num(sm[p, "ci_lower"]),
      ci_upper   = jaspNg::jasp_cell_num(sm[p, "ci_upper"]),
      rhat_point = if (has_rh) jaspNg::jasp_cell_num(rhat_info$psrf[p, 1L]) else NULL,
      rhat_upper = if (has_rh) jaspNg::jasp_cell_num(rhat_info$psrf[p, 2L]) else NULL,
      neff       = jaspNg::jasp_cell_int(trunc(as.numeric(sm[p, "neff"])))
    )
  })

  export_meta <- list(
    jagsVersion = mcmc_res$jags_version,
    chains      = as.integer(mcmc_res$n_chains),
    samples     = as.integer(opts$samples),
    burnin      = as.integer(opts$burnin),
    thinning    = as.integer(eff_thinning),
    totalDraws  = total_draws,
    parameters  = I(as.list(shown_expanded))
  )
  if (isTRUE(rhat_info$mpsrf_success) && !is.null(rhat_info$mpsrf)) export_meta$mpsrf <- rhat_info$mpsrf
  if (!is.null(dic_res) && isTRUE(dic_res$ok)) {
    export_meta$dic <- list(meanDeviance = dic_res$mean_deviance, penalty = dic_res$penalty, dic = dic_res$dic)
  }

  report$table(
    id = "mcmc_summary", title = "MCMC Summary",
    columns = .jags_summary_columns(), rows = summary_rows,
    footnotes = footnotes, export = export_meta
  )

  # ── 2. Optional DIC Table ──────────────────────────────────────────────────
  if (!is.null(dic_res) && isTRUE(dic_res$ok)) {
    report$table(
      id      = "dic_table",
      title   = "Deviance Information Criterion (DIC)",
      columns = list(
        jaspNg::jasp_col("metric", "Statistic", "string"),
        jaspNg::jasp_col("value",  "Value",     "number")
      ),
      rows = list(
        list(metric = "Mean deviance",            value = jaspNg::jasp_cell_num(dic_res$mean_deviance)),
        list(metric = "Penalty (pD)",             value = jaspNg::jasp_cell_num(dic_res$penalty)),
        list(metric = "Penalized deviance (DIC)", value = jaspNg::jasp_cell_num(dic_res$dic))
      ),
      footnotes = c(sprintf(
        "Computed with rjags::dic.samples() (JAGS %s; %d chains, %d iterations, thinning = %d).",
        dic_res$jags_version, mcmc_res$n_chains, as.integer(opts$samples), eff_thinning
      ))
    )
  }

  # ── 3. Diagnostic MCMC Plots (Pure Vega-Lite v6 via `jaspGraphsNg`) ────────
  plot_params <- if (isTRUE(opts$deviance)) shown_expanded else setdiff(shown_expanded, "deviance")
  if (length(plot_params) > 0L) {
    add_param_plots <- function(sec_id, sec_title, prefix, w, h, fn) {
      .jags_add_section(report, sec_id, sec_title, function(sub) {
        for (k in seq_along(plot_params)) {
          p <- plot_params[k]
          sub$plot(
            id = jaspNg::jasp_safe_slug_id(prefix, p, idx = k),
            title = p, spec_or_chart = fn(p), width = w, height = h
          )
        }
      })
    }

    if (isTRUE(opts$density_plot)) {
      add_param_plots("marginal_density", "Marginal Density", "density", 460L, 300L, function(p) {
        jags_plot_density(shown_draws, p, aggregated = opts$aggregated_chains,
                          color_scheme = opts$color_scheme, show_legend = opts$legend)
      })
    }
    if (isTRUE(opts$histogram_plot)) {
      add_param_plots("marginal_histogram", "Marginal Histogram", "histogram", 460L, 300L, function(p) {
        jags_plot_histogram(shown_draws, p, aggregated = opts$aggregated_chains,
                            color_scheme = opts$color_scheme, show_legend = opts$legend)
      })
    }
    if (isTRUE(opts$trace_plot)) {
      add_param_plots("trace_plots", "Trace Plots", "trace", 480L, 280L, function(p) {
        jags_plot_trace(shown_draws, p, color_scheme = opts$color_scheme, show_legend = opts$legend)
      })
    }
    if (isTRUE(opts$auto_cor_plot)) {
      add_param_plots("autocorrelation_plots", "Autocorrelation Plots", "autocor", 480L, 300L, function(p) {
        jags_plot_autocor(shown_draws, p, max_lags = opts$auto_cor_plot_lags,
                          plot_type = opts$auto_cor_plot_type,
                          color_scheme = opts$color_scheme, show_legend = opts$legend)
      })
    }

    if (isTRUE(opts$bivariate_scatter_plot)) {
      if (length(plot_params) < 2L) {
        report$callout(
          id = "bivariate_scatter_warning",
          content = "At least two parameters need to be monitored and shown to make a bivariate scatter plot!",
          level = "warning", title = "Bivariate Scatter Plot"
        )
      } else {
        biv_params <- plot_params
        if (length(biv_params) > 12L) {
          biv_params <- biv_params[seq_len(12L)]
          report$callout(
            id = "bivariate_scatter_cap",
            content = sprintf("Showing the first 12 of %d parameters in the bivariate scatter matrix.", length(plot_params)),
            level = "info", title = "Bivariate Scatter Plot"
          )
        }
        biv <- jags_plot_bivariate_matrix(
          shown_draws, biv_params,
          diag_type = opts$bivariate_scatter_diagonal_type,
          offdiag_type = opts$bivariate_scatter_off_diagonal_type,
          color_scheme = opts$color_scheme
        )
        report$plot(
          id = "bivariate_scatter_plot", title = "Bivariate Scatter Plot",
          spec_or_chart = biv$spec, width = biv$width, height = biv$height
        )
      }
    }
  }

  # ── 4. Customizable Inference (loop OUTSIDE `jasp_step()`!) ────────────────
  ci_tabs <- opts$custom_inference
  active_indices <- which(vapply(ci_tabs, function(tab) {
    is.list(tab) && !is.null(jaspNg::jasp_cell_str(tab$parameter))
  }, logical(1L)))

  resolve_opt_col <- function(val) {
    s <- jaspNg::jasp_cell_str(val)
    if (is.null(s)) return(NULL)
    hit <- col_lookup$token_by_any[[s]]
    if (!is.null(hit) && !is.na(hit) && nzchar(hit)) unname(hit) else NULL
  }

  for (tab_idx in active_indices) {
    tab <- ci_tabs[[tab_idx]]
    param_nm <- trimws(as.character(tab$parameter)[1L])
    ov_data_col <- resolve_opt_col(tab$inference_data)
    ov_split_col <- resolve_opt_col(tab$data_split)
    ov_cols <- unique(c(ov_data_col, ov_split_col))
    ov_view <- if (!is.null(data) && length(ov_cols) > 0L) data$select(ov_cols) else NULL
    split_disp <- if (!is.null(ov_split_col)) unname(col_lookup$display_by_token[[ov_split_col]]) else ""

    # Call per-tab cached step (UI-only `tab$name` is NOT passed!)
    ci_res <- compute_custom_inference_tab(
      mcmc_res = mcmc_res, overlay_view = ov_view,
      parameter = param_nm, parameter_subset = tab$parameter_subset, parameter_order = tab$parameter_order,
      plots_type = tab$plots_type, shade_interval = tab$shade_interval_in_plot,
      plot_interval = tab$plot_interval, ci_level = tab$ci_level, hdi_level = tab$hdi_level,
      plot_custom_low = tab$plot_custom_low, plot_custom_high = tab$plot_custom_high,
      inference_data = ov_data_col, data_split = ov_split_col, split_display_name = split_disp,
      overlay_geom_type = tab$overlay_geom_type,
      overlay_bin_type = tab$overlay_histogram_bin_width_type,
      overlay_manual_bins = tab$overlay_histogram_manual_number_of_bins,
      want_mean = tab$mean, want_median = tab$median, want_mode = tab$mode,
      want_sd = tab$sd, want_rhat = tab$rhat, want_ess = tab$ess,
      want_inf_ci = tab$inference_ci, inf_ci_level = tab$inference_ci_level,
      want_inf_hdi = tab$inference_hdi, inf_hdi_level = tab$inference_hdi_level,
      want_inf_manual = tab$inference_manual,
      inf_custom_low = tab$inference_custom_low, inf_custom_high = tab$inference_custom_high
    )

    sec_id <- jaspNg::jasp_safe_slug_id("custom_inference", param_nm, idx = tab_idx)
    sec_title <- sprintf("Custom output for %s", param_nm)
    .jags_add_section(
      report, id = sec_id, title = sec_title,
      collapsed_by_default = (length(active_indices) > 1L),
      builder_fn = function(sub) {
        if (!isTRUE(ci_res$ok)) {
          sub$callout(id = paste0(sec_id, "_error"), content = ci_res$error, level = "warning", title = sec_title)
          return(invisible(NULL))
        }

        if (isTRUE(ci_res$want_plot) && is.data.frame(ci_res$dens_df)) {
          cap_txt <- NULL
          if (is.list(ci_res$overlay_obj) && identical(ci_res$overlay_obj$kind, "warning")) {
            cap_txt <- ci_res$overlay_obj$warning
            sub$callout(id = paste0(sec_id, "_overlay_warn"), content = cap_txt, level = "warning", title = "Superimposed Data")
          }
          plt_obj <- jags_plot_stacked_density(
            dens_df = ci_res$dens_df, params_unicode = ci_res$params_unicode,
            param_title = param_nm, ribbon_df = ci_res$ribbon_df, overlay_obj = ci_res$overlay_obj
          )
          sub$plot(
            id = paste0(sec_id, "_stacked_density"), title = "Stacked density",
            spec_or_chart = plt_obj$spec, caption = cap_txt, width = plt_obj$width, height = plt_obj$height
          )
        }

        if (isTRUE(ci_res$has_any_stat) && !is.null(ci_res$table_rows)) {
          cols <- list(jaspNg::jasp_col("parameter", "Parameter", "string"))
          if (isTRUE(tab$mean))   cols[[length(cols) + 1L]] <- jaspNg::jasp_col("mean",   "Mean",   "number", overtitle = "Statistic")
          if (isTRUE(tab$median)) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("median", "Median", "number", overtitle = "Statistic")
          if (isTRUE(tab$mode))   cols[[length(cols) + 1L]] <- jaspNg::jasp_col("mode",   "Mode",   "number", overtitle = "Statistic")
          if (isTRUE(tab$sd))     cols[[length(cols) + 1L]] <- jaspNg::jasp_col("sd",     "SD",     "number", overtitle = "Statistic")
          if (isTRUE(tab$inference_ci)) {
            ov <- sprintf("%s%% Credible Interval", .jags_fmt_pct(tab$inference_ci_level))
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("cri_lower", "Lower", "number", overtitle = ov)
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("cri_upper", "Upper", "number", overtitle = ov)
          }
          if (isTRUE(tab$inference_hdi)) {
            ov <- sprintf("%s%% HDI", .jags_fmt_pct(tab$inference_hdi_level))
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("hdi_lower", "Lower", "number", overtitle = ov)
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("hdi_upper", "Upper", "number", overtitle = ov)
          }
          if (isTRUE(tab$inference_manual)) {
            lo_m <- min(as.numeric(tab$inference_custom_low), as.numeric(tab$inference_custom_high))
            hi_m <- max(as.numeric(tab$inference_custom_low), as.numeric(tab$inference_custom_high))
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("custom_area", sprintf("\u2119(%g < \u03B8 < %g)", lo_m, hi_m), "number")
          }
          if (isTRUE(tab$rhat)) {
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("rhat_point", "Point est.", "number", overtitle = "Rhat")
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("rhat_upper", "Upper CI",   "number", overtitle = "Rhat")
          }
          if (isTRUE(tab$ess)) {
            cols[[length(cols) + 1L]] <- jaspNg::jasp_col("neff", "Effective Sample Size", "int")
          }

          tab_fns <- character(0)
          if (isTRUE(tab$rhat) && isTRUE(ci_res$rhat_failed)) {
            tab_fns <- c(tab_fns, "Failed to compute the Rhat statistic. This is expected if the model contains discrete parameters.")
          } else if (isTRUE(tab$rhat) && isTRUE(ci_res$single_chain)) {
            tab_fns <- c(tab_fns, "Rhat statistic cannot be computed for only one chain.")
          }

          sub$table(
            id = paste0(sec_id, "_table"), title = sprintf("Inference for %s", param_nm),
            columns = cols, rows = ci_res$table_rows,
            footnotes = if (length(tab_fns) > 0L) tab_fns else NULL
          )
        }
      }
    )
  }

  # ── 5. NEO Live Workspace Dataset Export (replaces legacy disk file export) ─
  if (isTRUE(opts$export_samples) && length(shown_expanded) > 0L) {
    n_it <- dim(shown_draws)[1L]
    n_ch <- dim(shown_draws)[2L]
    draws_df <- data.frame(
      chain     = as.integer(rep(seq_len(n_ch), each = n_it)),
      iteration = as.integer(rep(seq_len(n_it), times = n_ch)),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    for (p in shown_expanded) draws_df[[p]] <- as.numeric(shown_draws[, , p])

    col_types <- stats::setNames(rep("scale", ncol(draws_df)), names(draws_df))
    col_types[["chain"]] <- "nominal"
    ds_title <- jaspNg::jasp_cell_str(opts$export_samples_title, default = "JAGS MCMC Samples")

    report$output_dataset(
      key          = "mcmc_samples",
      title        = ds_title,
      data         = draws_df,
      description  = sprintf("Posterior MCMC samples (%d chains x %d iterations = %d draws).", n_ch, n_it, nrow(draws_df)),
      column_types = as.list(col_types)
    )
    report$data(
      id    = "mcmc_draws_data",
      title = ds_title,
      data  = list(
        chains     = as.integer(n_ch),
        iterations = as.integer(n_it),
        totalDraws = as.integer(nrow(draws_df)),
        parameters = I(as.list(shown_expanded))
      ),
      df    = draws_df
    )
  }

  report
}
