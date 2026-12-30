# Pure `jaspGraphsNg` theme-free Vega-Lite v6 plots for `jaspJagsNg`:
#   - Marginal Density (aggregated & per-chain via `jg_fft_kde`)
#   - Marginal Histogram & Discrete Bar Chart (aggregated & per-chain)
#   - Trace Plot (via `jg_trace_plot` with JAGS color schemes & legend control)
#   - Autocorrelation Plot (lines & bars; `jg_acf_pacf` for single chain, dodged bars for multi-chain)
#   - Bivariate Scatter Matrix (diagonal density/histogram; off-diagonal 2D binned density or contours)
#   - Customizable Inference Stacked Density (ridgeline with CI/HDI/manual shading + empirical data overlay)

.jags_get_param_chains <- function(chain_mats, param) {
  lapply(chain_mats, function(m) as.numeric(m[, param]))
}

.jags_pool_param <- function(chain_mats, param) {
  unlist(lapply(chain_mats, function(m) as.numeric(m[, param])), use.names = FALSE)
}

.jags_bin_counts <- function(x, edges) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  nbins <- length(edges) - 1L
  if (length(x) == 0L || nbins <= 0L) return(integer(max(0L, nbins)))
  idx <- findInterval(x, edges, rightmost.closed = TRUE, all.inside = TRUE)
  tabulate(idx, nbins = nbins)
}

.jags_kde_safe <- function(x, n_grid = 512L) {
  v <- as.numeric(x)
  v <- v[is.finite(v)]
  if (length(v) < 2L || all(v == v[1L])) return(NULL)
  tryCatch(jaspGraphsNg::jg_fft_kde(v, n_grid = as.integer(n_grid)), error = function(e) NULL)
}

# ── 1. Marginal Density Plot ──────────────────────────────────────────────────

jags_plot_density <- function(chain_mats, param,
                              aggregated = TRUE,
                              color_scheme = "colorblind",
                              show_legend = TRUE,
                              x_title = param,
                              y_title = "Density",
                              width = 460L, height = 300L) {
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) x_title else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) y_title else NULL

  if (isTRUE(aggregated)) {
    all_v <- .jags_pool_param(chain_mats, param)
    all_v <- all_v[is.finite(all_v)]
    kd <- .jags_kde_safe(all_v, n_grid = 512L)
    if (is.null(kd)) {
      val0 <- if (length(all_v) > 0L) all_v[1L] else 0.0
      df_rule <- data.frame(x = val0)
      return(
        jaspGraphsNg::vl_chart(df_rule) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param))
          ) |>
          jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
      )
    }
    df <- data.frame(x = kd$x, y = kd$y, ord = seq_along(kd$x))
    x_enc <- jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    y_enc <- jaspGraphsNg::vl_q("y", title = y_lbl, scale = jaspGraphsNg::vl_scale(zero = TRUE))
    tt <- list(
      jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param),
      jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
    )
    area <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
    line <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("ord"), tooltip = tt)
    return(
      jaspGraphsNg::vl_layer(area, line) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  # Per-chain density curves
  n_chains <- length(chain_mats)
  chain_levels <- paste("Chain", seq_len(n_chains))
  parts <- list()
  for (ci in seq_len(n_chains)) {
    v <- as.numeric(chain_mats[[ci]][, param])
    v <- v[is.finite(v)]
    kd <- .jags_kde_safe(v, n_grid = 256L)
    if (!is.null(kd)) {
      parts[[length(parts) + 1L]] <- data.frame(
        x     = kd$x,
        y     = kd$y,
        ord   = seq_along(kd$x),
        chain = rep(chain_levels[ci], length(kd$x)),
        stringsAsFactors = FALSE
      )
    } else if (length(v) > 0L) {
      parts[[length(parts) + 1L]] <- data.frame(
        x     = c(v[1L], v[1L]),
        y     = c(0.0, 1.0),
        ord   = c(1L, 2L),
        chain = rep(chain_levels[ci], 2L),
        stringsAsFactors = FALSE
      )
    }
  }
  df <- if (length(parts) > 0L) do.call(rbind, parts) else data.frame(x = 0.0, y = 0.0, ord = 1L, chain = "Chain 1")
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)
  col_enc <- jaspGraphsNg::vl_n(
    "chain",
    title  = "Chain",
    sort   = chain_levels,
    scale  = col_scale,
    legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
  )
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = x_lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y     = jaspGraphsNg::vl_q("y", title = y_lbl, scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      color = col_enc,
      order = jaspGraphsNg::vl_q("ord"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = "Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── 2. Marginal Histogram / Discrete Bar Plot ─────────────────────────────────

jags_plot_histogram <- function(chain_mats, param,
                                aggregated = TRUE,
                                color_scheme = "colorblind",
                                show_legend = TRUE,
                                x_title = param,
                                y_title = "Counts",
                                width = 460L, height = 300L) {
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) x_title else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) y_title else NULL

  all_v <- .jags_pool_param(chain_mats, param)
  all_v <- all_v[is.finite(all_v)]
  uniq_v <- sort(unique(all_v))
  is_discrete <- length(uniq_v) <= 25L

  n_chains <- length(chain_mats)
  chain_levels <- paste("Chain", seq_len(n_chains))

  if (is_discrete && length(uniq_v) > 0L) {
    u_labels <- format(uniq_v, trim = TRUE, scientific = FALSE)
    if (isTRUE(aggregated)) {
      cnts <- vapply(uniq_v, function(u) sum(all_v == u), integer(1L))
      df <- data.frame(
        val   = u_labels,
        count = as.integer(cnts),
        stringsAsFactors = FALSE
      )
      return(
        jaspGraphsNg::vl_chart(df) |>
          jaspGraphsNg::vl_mark_bar(opacity = 0.85, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_o("val", title = x_lbl, sort = u_labels),
            y = jaspGraphsNg::vl_q("count", title = y_lbl),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("val:O", title = param),
              jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
            )
          ) |>
          jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
      )
    }

    parts <- lapply(seq_len(n_chains), function(ci) {
      vc <- as.numeric(chain_mats[[ci]][, param])
      vc <- vc[is.finite(vc)]
      cnts <- vapply(uniq_v, function(u) sum(vc == u), integer(1L))
      data.frame(
        val   = u_labels,
        count = as.integer(cnts),
        chain = rep(chain_levels[ci], length(uniq_v)),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, parts)
    col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)
    col_enc <- jaspGraphsNg::vl_n(
      "chain",
      title  = "Chain",
      sort   = chain_levels,
      scale  = col_scale,
      legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
    )
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.85, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_o("val", title = x_lbl, sort = u_labels),
          xOffset = jaspGraphsNg::vl_n("chain", sort = chain_levels),
          y       = jaspGraphsNg::vl_q("count", title = y_lbl),
          color   = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
            jaspGraphsNg::vl_tooltip("val:O", title = param),
            jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  # Continuous pre-binned histogram
  edges <- jaspGraphsNg::jg_histogram_bin_edges(all_v, bin_width_type = "sturges")$edges
  b0 <- as.numeric(edges[-length(edges)])
  b1 <- as.numeric(edges[-1L])

  if (isTRUE(aggregated)) {
    cnts <- .jags_bin_counts(all_v, edges)
    df <- data.frame(bin_start = b0, bin_end = b1, count = as.integer(cnts))
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.82, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_lbl,
                                  scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          x2 = jaspGraphsNg::vl_field("bin_end"),
          y  = jaspGraphsNg::vl_q("count", title = y_lbl),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".4f", title = "Bin start"),
            jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".4f", title = "Bin end"),
            jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  parts <- lapply(seq_len(n_chains), function(ci) {
    cnts <- .jags_bin_counts(chain_mats[[ci]][, param], edges)
    data.frame(
      bin_start = b0,
      bin_end   = b1,
      count     = as.integer(cnts),
      chain     = rep(chain_levels[ci], length(b0)),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, parts)
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)
  col_enc <- jaspGraphsNg::vl_n(
    "chain",
    title  = "Chain",
    sort   = chain_levels,
    scale  = col_scale,
    legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
  )
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.50, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_lbl,
                                 scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      x2    = jaspGraphsNg::vl_field("bin_end"),
      y     = jaspGraphsNg::vl_q("count", stack = NULL, title = y_lbl),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".4f", title = "Bin start"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".4f", title = "Bin end"),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── 3. Trace Plot (built on `jaspGraphsNg::jg_trace_plot`) ────────────────────

jags_plot_trace <- function(chain_mats, param,
                            color_scheme = "colorblind",
                            show_legend = TRUE,
                            width = 480L, height = 280L) {
  chain_list <- .jags_get_param_chains(chain_mats, param)
  n_chains <- length(chain_list)
  chain_levels <- paste("Chain", seq_len(n_chains))
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)

  jaspGraphsNg::jg_trace_plot(
    chains          = chain_list,
    parameter_label = param,
    x_label         = "Iteration",
    width           = as.integer(width),
    height          = as.integer(height)
  ) |>
    jaspGraphsNg::vl_encode(
      color = jaspGraphsNg::vl_n(
        "chain",
        title  = "Chain",
        sort   = chain_levels,
        scale  = col_scale,
        legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
      )
    )
}

# ── 4. Autocorrelation Plot ───────────────────────────────────────────────────

jags_plot_autocor <- function(chain_mats, param,
                              max_lags = 20L,
                              plot_type = c("lines", "bars"),
                              color_scheme = "colorblind",
                              show_legend = TRUE,
                              width = 480L, height = 300L) {
  plot_type <- match.arg(plot_type)
  n_chains <- length(chain_mats)
  n_iter <- nrow(chain_mats[[1L]])
  eff_lags <- max(1L, min(as.integer(max_lags), max(1L, n_iter - 1L)))
  lags <- seq.int(0L, eff_lags)
  chain_levels <- paste("Chain", seq_len(n_chains))

  compute_acf_vec <- function(v) {
    v <- as.numeric(v)
    if (length(v) < 2L || !any(is.finite(v)) || all(v == v[1L], na.rm = TRUE)) {
      res <- rep(0.0, length(lags))
      res[1L] <- 1.0
      return(res)
    }
    raw <- tryCatch(
      as.numeric(stats::acf(v, type = "correlation", lag.max = eff_lags, plot = FALSE, na.action = stats::na.pass)$acf),
      error = function(e) c(1.0, rep(0.0, eff_lags))
    )
    if (length(raw) < length(lags)) {
      raw <- c(raw, rep(0.0, length(lags) - length(raw)))
    }
    raw[!is.finite(raw)] <- 0.0
    raw[seq_len(length(lags))]
  }

  acf_list <- lapply(seq_len(n_chains), function(ci) compute_acf_vec(chain_mats[[ci]][, param]))

  # Single-chain bar correlogram delegates directly to `jaspGraphsNg::jg_acf_pacf`
  if (identical(plot_type, "bars") && n_chains == 1L) {
    return(
      jaspGraphsNg::jg_acf_pacf(
        lags    = lags,
        values  = acf_list[[1L]],
        y_title = "Autocorrelation",
        x_title = "Lag",
        show_ci = FALSE,
        style   = "bar",
        width   = as.integer(width),
        height  = as.integer(height)
      )
    )
  }

  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)
  col_enc <- jaspGraphsNg::vl_n(
    "chain",
    title  = "Chain",
    sort   = chain_levels,
    scale  = col_scale,
    legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
  )

  all_acf <- unlist(acf_list, use.names = FALSE)
  y_lo <- min(-0.1, min(all_acf, na.rm = TRUE) - 0.05)
  y_hi <- max(1.0, max(all_acf, na.rm = TRUE) + 0.05)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_lo, y_hi), zero = FALSE)
  y_enc <- jaspGraphsNg::vl_q("acf", title = "Autocorrelation", scale = y_scale)

  zero_rule <- jaspGraphsNg::vl_chart(data.frame(y0 = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 1.1, opacity = 0.65, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", title = "Autocorrelation", scale = y_scale))

  if (identical(plot_type, "lines")) {
    parts <- lapply(seq_len(n_chains), function(ci) {
      data.frame(
        lag   = lags,
        acf   = acf_list[[ci]],
        chain = rep(chain_levels[ci], length(lags)),
        stringsAsFactors = FALSE
      )
    })
    df <- do.call(rbind, parts)
    x_enc <- jaspGraphsNg::vl_q(
      "lag",
      title = "Lag",
      scale = jaspGraphsNg::vl_scale(domain = c(0L, eff_lags), zero = FALSE),
      axis  = jaspGraphsNg::vl_axis(tickMinStep = 1L)
    )
    lines <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = x_enc,
        y     = y_enc,
        color = col_enc,
        order = jaspGraphsNg::vl_q("lag"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
          jaspGraphsNg::vl_tooltip("lag:Q", format = "d", title = "Lag"),
          jaspGraphsNg::vl_tooltip("acf:Q", format = ".4f", title = "Autocorrelation")
        )
      )
    return(
      jaspGraphsNg::vl_layer(zero_rule, lines) |>
        jaspGraphsNg::vl_resolve_scale(color = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared") |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  # Multi-chain dodged bar correlogram
  lag_labels <- as.character(lags)
  tick_vals <- if (length(lag_labels) > 21L) {
    step <- max(1L, as.integer(ceiling(length(lag_labels) / 10L)))
    lag_labels[seq.int(1L, length(lag_labels), by = step)]
  } else {
    lag_labels
  }
  parts <- lapply(seq_len(n_chains), function(ci) {
    data.frame(
      lag   = lag_labels,
      acf   = acf_list[[ci]],
      chain = rep(chain_levels[ci], length(lags)),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, parts)
  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_o("lag", title = "Lag", sort = lag_labels,
                                   axis = jaspGraphsNg::vl_axis(values = tick_vals)),
      xOffset = jaspGraphsNg::vl_n("chain", sort = chain_levels),
      y       = y_enc,
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("lag:O", title = "Lag"),
        jaspGraphsNg::vl_tooltip("acf:Q", format = ".4f", title = "Autocorrelation")
      )
    )
  jaspGraphsNg::vl_layer(zero_rule, bars) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── 5. Bivariate Scatter Matrix (2D Binned Density / Contours + Diagonal) ─────

.jags_kde2d <- function(x, y, n = 32L) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) return(NULL)
  hx <- jaspGraphsNg::jg_bw_nrd0(x)
  hy <- jaspGraphsNg::jg_bw_nrd0(y)
  if (!is.finite(hx) || hx <= 0 || !is.finite(hy) || hy <= 0) return(NULL)

  # Subsample deterministically if massive to keep 2D KDE fast (<15 ms)
  if (length(x) > 4000L) {
    keep_idx <- unique(as.integer(round(seq(1L, length(x), length.out = 4000L))))
    x <- x[keep_idx]
    y <- y[keep_idx]
  }
  gx <- seq(min(x) - 1.5 * hx, max(x) + 1.5 * hx, length.out = as.integer(n))
  gy <- seq(min(y) - 1.5 * hy, max(y) + 1.5 * hy, length.out = as.integer(n))
  ax <- outer(gx, x, "-") / hx
  ay <- outer(gy, y, "-") / hy
  z <- tcrossprod(stats::dnorm(ax), stats::dnorm(ay)) / (length(x) * hx * hy)
  list(x = gx, y = gy, z = z)
}

.jags_bivariate_cell <- function(x, y, param_x, param_y,
                                 offdiag_type = c("hexagon", "contour"),
                                 color_scheme = "colorblind",
                                 x_title = NULL, y_title = NULL,
                                 cell_size = 180L) {
  offdiag_type <- match.arg(offdiag_type)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  cont_scheme <- jaspGraphsNg::jg_resolve_continuous_scheme(color_scheme)

  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) {
    pts <- data.frame(x = x, y = y)
    if (nrow(pts) > 1000L) pts <- pts[as.integer(round(seq(1L, nrow(pts), length.out = 1000L))), , drop = FALSE]
    return(
      jaspGraphsNg::vl_chart(pts) |>
        jaspGraphsNg::vl_mark_circle(size = 24, opacity = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param_x),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = param_y)
          )
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
    )
  }

  if (identical(offdiag_type, "contour")) {
    kd2 <- .jags_kde2d(x, y, n = 32L)
    cl_fn <- tryCatch(getFromNamespace("contourLines", "grDevices"), error = function(e) NULL)
    if (!is.null(kd2) && is.function(cl_fn)) {
      cl <- tryCatch(cl_fn(kd2$x, kd2$y, kd2$z, nlevels = 8L), error = function(e) list())
      if (length(cl) > 0L) {
        parts <- lapply(seq_along(cl), function(k) {
          seg <- cl[[k]]
          data.frame(
            x       = as.numeric(seg$x),
            y       = as.numeric(seg$y),
            level   = rep(as.numeric(seg$level), length(seg$x)),
            path_id = rep(paste0("c", k), length(seg$x)),
            ord     = seq_along(seg$x),
            stringsAsFactors = FALSE
          )
        })
        df_c <- do.call(rbind, parts)
        return(
          jaspGraphsNg::vl_chart(df_c) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 1.4, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x      = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
              y      = jaspGraphsNg::vl_q("y", title = y_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
              detail = jaspGraphsNg::vl_n("path_id"),
              order  = jaspGraphsNg::vl_q("ord"),
              color  = jaspGraphsNg::vl_q(
                "level",
                scale  = jaspGraphsNg::vl_scale(scheme = cont_scheme),
                legend = NULL
              ),
              tooltip = list(
                jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param_x),
                jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = param_y),
                jaspGraphsNg::vl_tooltip("level:Q", format = ".4g", title = "Density")
              )
            ) |>
            jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
        )
      }
    }
  }

  # 2D binned density heatmap ("hexagon" mode — zero hexbin dependency, zoom-safe Vega-Lite v6!)
  nb <- 20L
  rx <- range(x)
  ry <- range(y)
  ex <- seq(rx[1L], rx[2L], length.out = nb + 1L)
  ey <- seq(ry[1L], ry[2L], length.out = nb + 1L)
  ix <- findInterval(x, ex, rightmost.closed = TRUE, all.inside = TRUE)
  iy <- findInterval(y, ey, rightmost.closed = TRUE, all.inside = TRUE)
  cell_id <- (iy - 1L) * nb + ix
  cnts <- tabulate(cell_id, nbins = nb * nb)
  nz <- which(cnts > 0L)
  gy_i <- ((nz - 1L) %/% nb) + 1L
  gx_i <- ((nz - 1L) %% nb) + 1L
  df_hex <- data.frame(
    x0      = ex[gx_i],
    x1      = ex[gx_i + 1L],
    y0      = ey[gy_i],
    y1      = ey[gy_i + 1L],
    count   = as.integer(cnts[nz]),
    density = as.numeric(cnts[nz]) / length(x)
  )
  jaspGraphsNg::vl_chart(df_hex) |>
    jaspGraphsNg::vl_mark_rect(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x0", bin = list(binned = TRUE), title = x_title,
                                 scale = jaspGraphsNg::vl_scale(domain = rx, zero = FALSE)),
      x2    = jaspGraphsNg::vl_field("x1"),
      y     = jaspGraphsNg::vl_q("y0", bin = list(binned = TRUE), title = y_title,
                                 scale = jaspGraphsNg::vl_scale(domain = ry, zero = FALSE)),
      y2    = jaspGraphsNg::vl_field("y1"),
      color = jaspGraphsNg::vl_q(
        "density",
        scale  = jaspGraphsNg::vl_scale(scheme = cont_scheme),
        legend = NULL
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x0:Q", format = ".3f", title = paste0(param_x, " (low)")),
        jaspGraphsNg::vl_tooltip("y0:Q", format = ".3f", title = paste0(param_y, " (low)")),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Draws"),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
}

jags_plot_bivariate_matrix <- function(chain_mats, all_params,
                                       diag_type = c("density", "histogram"),
                                       offdiag_type = c("hexagon", "contour"),
                                       color_scheme = "colorblind") {
  diag_type <- match.arg(diag_type)
  offdiag_type <- match.arg(offdiag_type)
  n_p <- length(all_params)
  cell_size <- max(130L, min(200L, as.integer(round(620 / n_p))))

  pooled <- lapply(all_params, function(p) .jags_pool_param(chain_mats, p))
  names(pooled) <- all_params

  row_specs <- vector("list", n_p)
  for (i in seq_len(n_p)) {
    cells <- vector("list", n_p)
    for (j in seq_len(n_p)) {
      xt <- if (i == n_p) all_params[j] else NULL
      yt <- if (j == 1L) all_params[i] else NULL
      if (i == j) {
        if (identical(diag_type, "density")) {
          cells[[j]] <- jags_plot_density(
            chain_mats, all_params[j],
            aggregated = TRUE, color_scheme = color_scheme, show_legend = FALSE,
            x_title = xt, y_title = yt, width = cell_size, height = cell_size
          )
        } else {
          cells[[j]] <- jags_plot_histogram(
            chain_mats, all_params[j],
            aggregated = TRUE, color_scheme = color_scheme, show_legend = FALSE,
            x_title = xt, y_title = yt, width = cell_size, height = cell_size
          )
        }
      } else {
        cells[[j]] <- .jags_bivariate_cell(
          x            = pooled[[all_params[j]]],
          y            = pooled[[all_params[i]]],
          param_x      = all_params[j],
          param_y      = all_params[i],
          offdiag_type = offdiag_type,
          color_scheme = color_scheme,
          x_title      = xt,
          y_title      = yt,
          cell_size    = cell_size
        )
      }
    }
    row_specs[[i]] <- jaspGraphsNg::vl_hconcat(cells, spacing = 8L)
  }

  spec <- jaspGraphsNg::vl_vconcat(row_specs, spacing = 8L) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent", color = "independent")
  total_px <- as.integer(n_p * cell_size + max(0L, n_p - 1L) * 20L + 60L)
  list(spec = spec, width = total_px, height = total_px)
}

# ── 6. Stacked Density (Ridgeline) Plot for Customizable Inference ────────────

.jags_vega_label_expr <- function(labels) {
  escaped <- vapply(as.character(labels), function(s) {
    s <- gsub("\\\\", "\\\\\\\\", s)
    s <- gsub("\"", "\\\\\"", s, fixed = TRUE)
    paste0("\"", s, "\"")
  }, character(1L), USE.NAMES = FALSE)
  paste0("[", paste(escaped, collapse = ","), "][round(datum.value)]")
}

jags_plot_stacked_density <- function(dens_df, params_unicode, param_title,
                                      ribbon_df = NULL,
                                      overlay_obj = NULL,
                                      width = 460L, height = NULL) {
  n_p <- length(params_unicode)
  eff_h <- if (!is.null(height)) as.integer(height) else as.integer(max(260L, min(900L, 180L + 42L * n_p)))

  all_x <- dens_df$x[is.finite(dens_df$x)]
  if (!is.null(overlay_obj) && is.list(overlay_obj)) {
    if (identical(overlay_obj$kind, "density") && is.data.frame(overlay_obj$df)) {
      all_x <- c(all_x, overlay_obj$df$x[is.finite(overlay_obj$df$x)])
    } else if (identical(overlay_obj$kind, "histogram") && is.data.frame(overlay_obj$df)) {
      all_x <- c(all_x, overlay_obj$df$x0[is.finite(overlay_obj$df$x0)], overlay_obj$df$x1[is.finite(overlay_obj$df$x1)])
    }
  }
  x_rng <- if (length(all_x) > 0L) range(all_x) else c(0.0, 1.0)
  if (x_rng[1L] == x_rng[2L]) x_rng <- x_rng + c(-0.5, 0.5)
  x_pad <- 0.03 * (x_rng[2L] - x_rng[1L])
  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_rng[1L] - x_pad, x_rng[2L] + x_pad), zero = FALSE)

  y_max <- max(c(dens_df$y1, n_p - 0.1), na.rm = TRUE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(-0.08, y_max + 0.12), zero = FALSE)
  y_axis <- jaspGraphsNg::vl_axis(
    values    = seq.int(0L, n_p - 1L),
    labelExpr = .jags_vega_label_expr(params_unicode),
    grid      = FALSE,
    ticks     = FALSE,
    domain    = FALSE,
    title     = "Density"
  )

  x_enc_fn <- function(field = "x") {
    jaspGraphsNg::vl_q(field, title = param_title, scale = x_scale)
  }
  y_enc_fn <- function(field = "y1") {
    jaspGraphsNg::vl_q(field, title = "Density", scale = y_scale, axis = y_axis)
  }

  layers <- list()

  # Layer 1: Baseline rules for each ridge
  base_df <- data.frame(y0 = as.numeric(seq.int(0L, n_p - 1L)))
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(base_df) |>
    jaspGraphsNg::vl_mark_rule(opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = y_enc_fn("y0"))

  # Layer 2: Optional shaded interval ribbon (CI / HDI / manual)
  if (!is.null(ribbon_df) && is.data.frame(ribbon_df) && nrow(ribbon_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ribbon_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.38, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x      = x_enc_fn("x"),
        y      = y_enc_fn("y0"),
        y2     = jaspGraphsNg::vl_field("y1"),
        detail = jaspGraphsNg::vl_n("param")
      )
  }

  # Layer 3: Optional empirical data overlay (histogram or dashed density)
  if (!is.null(overlay_obj) && is.list(overlay_obj) && is.data.frame(overlay_obj$df) && nrow(overlay_obj$df) > 0L) {
    if (identical(overlay_obj$kind, "histogram")) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(overlay_obj$df) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.38, strokeWidth = 0.8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x      = x_enc_fn("x0"),
          x2     = jaspGraphsNg::vl_field("x1"),
          y      = y_enc_fn("y0"),
          y2     = jaspGraphsNg::vl_field("y1"),
          detail = jaspGraphsNg::vl_n("param")
        )
    } else if (identical(overlay_obj$kind, "density")) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(overlay_obj$df) |>
        jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.85, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x      = x_enc_fn("x"),
          y      = y_enc_fn("y1"),
          detail = jaspGraphsNg::vl_n("param"),
          order  = jaspGraphsNg::vl_q("ord")
        )
    }
  }

  # Layer 4: Posterior density curves
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dens_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x      = x_enc_fn("x"),
      y      = y_enc_fn("y1"),
      detail = jaspGraphsNg::vl_n("param"),
      order  = jaspGraphsNg::vl_q("ord"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("param_label:N", title = "Parameter"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param_title),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    )

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = eff_h)
  list(spec = spec, width = as.integer(width), height = eff_h)
}
