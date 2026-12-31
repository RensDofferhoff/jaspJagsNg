# Customizable Inference per-tab cached step (looped OUTSIDE the step in `R/jags.R`).
# Uses `jaspBayesNg::jb_extract_draws_array()`, `jb_equal_tailed_interval()`, `jb_hpd_interval()`,
# `jaspStatsNg::js_safe_mean()`, `jaspGraphsNg::jg_fft_kde()`, `jg_histogram_bin_edges()`,
# `jaspNg::jasp_factor_levels()`, `jasp_cell_num()`, and `jasp_cell_int()`.

.jags_posterior_mode <- function(draws) {
  kd <- .jags_kde_safe(draws, n_grid = 512L)
  if (is.null(kd) || length(kd$y) == 0L) {
    v <- draws[is.finite(draws)]
    return(if (length(v) > 0L) v[1L] else NA_real_)
  }
  kd$x[which.max(kd$y)]
}

.jags_compute_overlay_for_tab <- function(overlay_view, inference_data, data_split,
                                          split_display_name, param_order, params,
                                          y_scale_ref, overlay_geom_type,
                                          overlay_bin_type, overlay_manual_bins) {
  if (is.null(overlay_view) || is.null(inference_data) || !nzchar(inference_data)) return(NULL)
  df <- overlay_view$to_data_frame()
  if (!(inference_data %in% names(df))) return(NULL)
  raw_y <- jaspNg::jasp_to_numeric(df[[inference_data]])
  n_groups <- length(params)

  make_hist_part <- function(vals, edges, y0, param_lbl) {
    cnts <- .jags_bin_counts(vals, edges)
    dens <- cnts / (length(vals) * diff(edges))
    data.frame(
      x0 = edges[-length(edges)], x1 = edges[-1L],
      y0 = rep(y0, length(cnts)), y1 = y0 + (dens / y_scale_ref) * 0.85,
      param = rep(param_lbl, length(cnts)), stringsAsFactors = FALSE
    )
  }
  make_dens_part <- function(kd, y0, param_lbl) {
    data.frame(
      x = kd$x, y1 = y0 + (kd$y / y_scale_ref) * 0.85,
      ord = seq_along(kd$x), param = rep(param_lbl, length(kd$x)), stringsAsFactors = FALSE
    )
  }
  compute_edges <- function(vals) {
    jaspGraphsNg::jg_histogram_bin_edges(
      vals, bin_width_type = overlay_bin_type,
      manual_bins = overlay_manual_bins, use_pretty = !identical(overlay_bin_type, "manual")
    )$edges
  }

  has_split <- !is.null(data_split) && nzchar(data_split) && (data_split %in% names(df))
  if (!has_split) {
    yv <- raw_y[is.finite(raw_y)]
    if (length(yv) < 2L) return(NULL)
    if (identical(overlay_geom_type, "histogram")) {
      edges <- compute_edges(yv)
      parts <- lapply(seq_len(n_groups), function(gi) make_hist_part(yv, edges, as.numeric(gi - 1L), params[gi]))
      return(list(kind = "histogram", df = do.call(rbind, parts), warning = NULL))
    }
    kd <- .jags_kde_safe(yv, n_grid = 256L)
    if (is.null(kd)) return(NULL)
    parts <- lapply(seq_len(n_groups), function(gi) make_dens_part(kd, as.numeric(gi - 1L), params[gi]))
    return(list(kind = "density", df = do.call(rbind, parts), warning = NULL))
  }

  # Split empirical overlay by canonical `jaspNg::jasp_factor_levels()` order (never alphabetically sorted!)
  split_vec <- df[[data_split]]
  lvls <- jaspNg::jasp_factor_levels(split_vec)
  if (length(lvls) < length(param_order)) {
    return(list(
      kind    = "warning",
      df      = NULL,
      warning = sprintf(
        "There are fewer levels in \"Split by\" (%s has %d levels) than in the parameter or parameter subset (%d levels).",
        split_display_name, length(lvls), length(param_order)
      )
    ))
  }

  fac_chr <- as.character(jaspNg::jasp_to_factor(split_vec, levels = lvls))
  lvls_ordered <- lvls[param_order]
  keep_all <- is.finite(raw_y) & !is.na(fac_chr) & (fac_chr %in% lvls_ordered)
  if (!any(keep_all)) return(NULL)

  is_hist <- identical(overlay_geom_type, "histogram")
  edges <- if (is_hist) compute_edges(raw_y[keep_all]) else NULL
  parts <- list()
  for (gi in seq_len(n_groups)) {
    g_vals <- raw_y[is.finite(raw_y) & !is.na(fac_chr) & fac_chr == lvls_ordered[gi]]
    if (is_hist) {
      if (length(g_vals) == 0L) next
      parts[[length(parts) + 1L]] <- make_hist_part(g_vals, edges, as.numeric(gi - 1L), params[gi])
    } else {
      kd <- .jags_kde_safe(g_vals, n_grid = 256L)
      if (is.null(kd)) next
      parts[[length(parts) + 1L]] <- make_dens_part(kd, as.numeric(gi - 1L), params[gi])
    }
  }
  if (length(parts) == 0L) return(NULL)
  list(kind = if (is_hist) "histogram" else "density", df = do.call(rbind, parts), warning = NULL)
}

# Per-tab cached step: receives ONLY this tab's scalar options + projected `overlay_view` + `mcmc_res`
# (keyed by STEP_REF(mcmc_res) in O(1)!). UI-only tab `name` is intentionally omitted!
compute_custom_inference_tab <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mcmc_res, overlay_view, parameter, parameter_subset, parameter_order,
           plots_type, shade_interval, plot_interval, ci_level, hdi_level,
           plot_custom_low, plot_custom_high,
           inference_data, data_split, split_display_name,
           overlay_geom_type, overlay_bin_type, overlay_manual_bins,
           want_mean, want_median, want_mode, want_sd, want_rhat, want_ess,
           want_inf_ci, inf_ci_level, want_inf_hdi, inf_hdi_level,
           want_inf_manual, inf_custom_low, inf_custom_high) {
    jaspNg::jasp_check_cancelled()
    sub_arr <- tryCatch(
      jaspBayesNg::jb_extract_draws_array(mcmc_res$draws, pars = parameter),
      error = function(e) NULL
    )
    if (is.null(sub_arr)) {
      return(list(
        ok    = FALSE,
        error = sprintf("Parameter '%s' was not found in the monitored MCMC samples.", parameter)
      ))
    }
    params_total <- dimnames(sub_arr)[[3L]]

    sub_parsed <- .jags_parse_subset(parameter_subset, length(params_total))
    if (!isTRUE(sub_parsed$ok)) return(list(ok = FALSE, error = sub_parsed$error))
    params <- params_total[sub_parsed$indices]
    if (length(params) == 0L) {
      return(list(ok = FALSE, error = sprintf("No parameter elements selected for '%s'.", parameter)))
    }

    pooled_list <- stats::setNames(lapply(params, function(p) as.numeric(sub_arr[, , p])), params)

    # Order parameters for stacked density (smallest at bottom, largest at top)
    p_ord <- switch(
      parameter_order,
      orderMean   = order(vapply(pooled_list, jaspStatsNg::js_safe_mean, numeric(1L)), decreasing = FALSE),
      orderMedian = order(vapply(pooled_list, stats::median, numeric(1L), na.rm = TRUE), decreasing = FALSE),
      orderSubset = rev(seq_along(params)),
      seq_along(params)
    )
    params <- params[p_ord]
    pooled_list <- pooled_list[params]
    params_uni <- .jags_param_to_unicode(params)

    # Stacked density data (only when stackedDensity plot is requested)
    want_plot <- identical(plots_type, "stackedDensity")
    dens_df <- NULL
    ribbon_df <- NULL
    overlay_obj <- NULL

    if (want_plot) {
      kdes <- lapply(pooled_list, function(v) .jags_kde_safe(v, n_grid = 256L))
      max_dens <- vapply(kdes, function(k) if (is.null(k)) 1.0 else max(k$y, na.rm = TRUE), numeric(1L))
      y_scale_ref <- as.numeric(stats::quantile(max_dens, probs = 0.85, names = FALSE))
      if (!is.finite(y_scale_ref) || y_scale_ref <= 0) y_scale_ref <- max(c(max_dens, 1.0))

      dens_df <- do.call(rbind, lapply(seq_along(params), function(k) {
        y0 <- as.numeric(k - 1L)
        kd <- kdes[[k]]
        if (!is.null(kd)) {
          data.frame(
            x = kd$x, y0 = rep(y0, length(kd$x)), y1 = y0 + (kd$y / y_scale_ref) * 0.85,
            density = kd$y, ord = seq_along(kd$x),
            param = rep(params[k], length(kd$x)), param_label = rep(params_uni[k], length(kd$x)),
            stringsAsFactors = FALSE
          )
        } else {
          v0 <- pooled_list[[k]][is.finite(pooled_list[[k]])]
          x0 <- if (length(v0) > 0L) v0[1L] else 0.0
          data.frame(
            x = c(x0, x0), y0 = c(y0, y0), y1 = c(y0, y0 + 0.85),
            density = c(0.0, 1.0), ord = c(1L, 2L),
            param = rep(params[k], 2L), param_label = rep(params_uni[k], 2L),
            stringsAsFactors = FALSE
          )
        }
      }))

      if (isTRUE(shade_interval)) {
        rib_parts <- list()
        for (k in seq_along(params)) {
          bnds <- switch(
            plot_interval,
            ci     = jaspBayesNg::jb_equal_tailed_interval(pooled_list[[k]], ci_level),
            hdi    = jaspBayesNg::jb_hpd_interval(pooled_list[[k]], hdi_level),
            manual = sort(c(as.numeric(plot_custom_low), as.numeric(plot_custom_high))),
            c(NA_real_, NA_real_)
          )
          sub_d <- dens_df[dens_df$param == params[k], , drop = FALSE]
          if (length(bnds) == 2L && all(!is.na(bnds))) {
            inside <- sub_d$x >= bnds[1L] & sub_d$x <= bnds[2L]
            if (any(inside)) rib_parts[[length(rib_parts) + 1L]] <- sub_d[inside, c("x", "y0", "y1", "param"), drop = FALSE]
          }
        }
        if (length(rib_parts) > 0L) ribbon_df <- do.call(rbind, rib_parts)
      }

      overlay_obj <- .jags_compute_overlay_for_tab(
        overlay_view = overlay_view, inference_data = inference_data,
        data_split = data_split, split_display_name = split_display_name,
        param_order = p_ord, params = params, y_scale_ref = y_scale_ref,
        overlay_geom_type = overlay_geom_type, overlay_bin_type = overlay_bin_type,
        overlay_manual_bins = overlay_manual_bins
      )
    }

    # Build table rows (reversed order so top row matches top ridge of stacked density plot!)
    has_any_stat <- any(c(
      want_mean, want_median, want_mode, want_sd, want_rhat, want_ess,
      want_inf_ci, want_inf_hdi, want_inf_manual
    ))
    table_rows <- NULL
    rhat_failed <- FALSE

    if (isTRUE(has_any_stat)) {
      rev_params <- rev(params)
      rev_uni <- rev(params_uni)
      sm <- mcmc_res$summary_df
      rhat_info <- mcmc_res$rhat
      custom_lo <- min(as.numeric(inf_custom_low), as.numeric(inf_custom_high))
      custom_hi <- max(as.numeric(inf_custom_low), as.numeric(inf_custom_high))
      rhat_failed <- isTRUE(want_rhat) && !isTRUE(rhat_info$ok) && !isTRUE(rhat_info$single_chain)

      table_rows <- lapply(seq_along(rev_params), function(idx) {
        p <- rev_params[idx]
        draws <- pooled_list[[p]]
        row <- list(parameter = rev_uni[idx])
        if (isTRUE(want_mean))   row["mean"]   <- list(jaspNg::jasp_cell_num(sm[p, "mean"]))
        if (isTRUE(want_median)) row["median"] <- list(jaspNg::jasp_cell_num(sm[p, "median"]))
        if (isTRUE(want_mode))   row["mode"]   <- list(jaspNg::jasp_cell_num(.jags_posterior_mode(draws)))
        if (isTRUE(want_sd))     row["sd"]     <- list(jaspNg::jasp_cell_num(sm[p, "sd"]))
        if (isTRUE(want_inf_ci)) {
          ci <- jaspBayesNg::jb_equal_tailed_interval(draws, inf_ci_level)
          row["cri_lower"] <- list(jaspNg::jasp_cell_num(ci[1L]))
          row["cri_upper"] <- list(jaspNg::jasp_cell_num(ci[2L]))
        }
        if (isTRUE(want_inf_hdi)) {
          hd <- jaspBayesNg::jb_hpd_interval(draws, inf_hdi_level)
          row["hdi_lower"] <- list(jaspNg::jasp_cell_num(hd[1L]))
          row["hdi_upper"] <- list(jaspNg::jasp_cell_num(hd[2L]))
        }
        if (isTRUE(want_inf_manual)) {
          fin_d <- draws[is.finite(draws)]
          row["custom_area"] <- list(jaspNg::jasp_cell_num(
            if (length(fin_d) > 0L) mean(fin_d > custom_lo & fin_d < custom_hi) else NA_real_
          ))
        }
        if (isTRUE(want_rhat)) {
          has_rh <- isTRUE(rhat_info$ok) && !is.null(rhat_info$psrf) && (p %in% rownames(rhat_info$psrf))
          row["rhat_point"] <- list(if (has_rh) jaspNg::jasp_cell_num(rhat_info$psrf[p, 1L]) else NULL)
          row["rhat_upper"] <- list(if (has_rh) jaspNg::jasp_cell_num(rhat_info$psrf[p, 2L]) else NULL)
        }
        if (isTRUE(want_ess)) {
          row["neff"] <- list(jaspNg::jasp_cell_int(trunc(as.numeric(sm[p, "neff"]))))
        }
        row
      })
    }

    list(
      ok             = TRUE,
      params         = params,
      params_unicode = params_uni,
      want_plot      = want_plot,
      dens_df        = dens_df,
      ribbon_df      = ribbon_df,
      overlay_obj    = overlay_obj,
      has_any_stat   = has_any_stat,
      table_rows     = table_rows,
      rhat_failed    = rhat_failed,
      single_chain   = isTRUE(mcmc_res$n_chains < 2L)
    )
  }
