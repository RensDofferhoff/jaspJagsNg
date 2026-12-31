# Pure `jaspGraphsNg` + `jaspBayesNg` theme-free Vega-Lite v6 plots for `jaspJagsNg`:
#   - Marginal Density (`jg_distribution_plot` aggregated; `jg_mcmc_density` per-chain)
#   - Marginal Histogram & Discrete Bar (`jg_histogram`, `jg_frequency_bar`)
#   - Trace Plot (`jg_trace_plot`)
#   - Autocorrelation (`jb_mcmc_diagnostics()$acf` + `jg_acf_pacf` / `jg_mcmc_autocorr` / `jg_curve_with_bands`)
#   - Bivariate Scatter Matrix (`jg_scatter`, `jg_contour_plot`, 2D binned heatmap)
#   - Customizable Inference Stacked Density (ridgeline with `jg_build_label_expr`, CI/HDI/manual shading, data overlay)

.jags_param_matrix <- function(draws, param) {
  matrix(draws[, , param], nrow = dim(draws)[1L], ncol = dim(draws)[2L])
}

.jags_bin_counts <- function(x, edges) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  nbins <- length(edges) - 1L
  if (length(x) == 0L || nbins <= 0L) return(integer(max(0L, nbins)))
  tabulate(findInterval(x, edges, rightmost.closed = TRUE, all.inside = TRUE), nbins = nbins)
}

.jags_kde_safe <- function(x, n_grid = 512L) {
  v <- as.numeric(x)
  v <- v[is.finite(v)]
  if (length(v) < 2L || all(v == v[1L])) return(NULL)
  tryCatch(jaspGraphsNg::jg_fft_kde(v, n_grid = as.integer(n_grid)), error = function(e) NULL)
}

.jags_patch_vl <- function(spec, fn) {
  cls <- class(spec)
  s <- unclass(spec)
  if (!is.null(s$encoding) || !is.null(s$mark)) s <- fn(s)
  if (is.list(s$layer)) {
    s$layer <- I(lapply(unclass(s$layer), function(ly) {
      ly_u <- unclass(ly)
      if (!is.null(ly_u$encoding) || !is.null(ly_u$mark)) ly_u <- fn(ly_u)
      ly_u
    }))
  }
  structure(s, class = cls)
}

.jags_ensure_clip <- function(node) {
  if (is.character(node$mark) && length(node$mark) == 1L) {
    node$mark <- list(type = node$mark, clip = TRUE)
  } else if (is.list(node$mark) && is.null(node$mark$clip)) {
    node$mark$clip <- TRUE
  }
  node
}

.jags_set_chain_color <- function(spec, chain_levels, color_scheme = "colorblind", show_legend = TRUE) {
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)
  out <- .jags_patch_vl(spec, function(node) {
    node <- .jags_ensure_clip(node)
    if (is.list(node$encoding$color) && isTRUE(node$encoding$color$field %in% c("chain", "group"))) {
      node$encoding$color <- jaspGraphsNg::vl_n(
        node$encoding$color$field,
        title  = "Chain",
        sort   = chain_levels,
        scale  = col_scale,
        legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
      )
    }
    node
  })
  if (!isTRUE(show_legend)) {
    cls <- class(out)
    s <- unclass(out)
    if (is.list(s$resolve) && is.list(s$resolve$legend)) {
      s$resolve$legend$color <- NULL
      if (length(s$resolve$legend) == 0L) s$resolve$legend <- NULL
      if (length(s$resolve) == 0L) s$resolve <- NULL
    }
    out <- structure(s, class = cls)
  }
  out
}

.jags_set_axes <- function(spec, x_title = NULL, y_title = NULL, strip_color_legend = FALSE) {
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) as.character(x_title)[1L] else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) as.character(y_title)[1L] else NULL
  .jags_patch_vl(spec, function(node) {
    node <- .jags_ensure_clip(node)
    if (is.list(node$encoding$x)) {
      if (is.null(x_lbl)) node$encoding$x["title"] <- list(NULL) else node$encoding$x$title <- x_lbl
    }
    if (is.list(node$encoding$y)) {
      if (is.null(y_lbl)) node$encoding$y["title"] <- list(NULL) else node$encoding$y$title <- y_lbl
    }
    if (isTRUE(strip_color_legend) && is.list(node$encoding$color)) {
      node$encoding$color["legend"] <- list(NULL)
    }
    node
  })
}

# ── 1. Marginal Density Plot ──────────────────────────────────────────────────

jags_plot_density <- function(draws, param,
                              aggregated = TRUE,
                              color_scheme = "colorblind",
                              show_legend = TRUE,
                              x_title = param,
                              y_title = "Density",
                              width = 460L, height = 300L) {
  mat <- .jags_param_matrix(draws, param)
  if (isTRUE(aggregated)) {
    all_v <- as.numeric(mat)
    all_v <- all_v[is.finite(all_v)]
    kd <- .jags_kde_safe(all_v, n_grid = 512L)
    if (is.null(kd)) {
      val0 <- if (length(all_v) > 0L) all_v[1L] else 0.0
      return(
        jaspGraphsNg::vl_chart(data.frame(x = val0)) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = if (!is.null(x_title) && nzchar(x_title)) x_title else NULL,
                                   scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            tooltip = list(jaspGraphsNg::vl_tooltip("x:Q", format = ".4f", title = param))
          ) |>
          jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
      )
    }
    return(
      jaspGraphsNg::jg_distribution_plot(
        x = kd$x, y = kd$y, type = "continuous", curve_label = "Density",
        x_label = x_title %||% param, y_label = y_title %||% "Density",
        width = as.integer(width), height = as.integer(height)
      ) |> .jags_set_axes(x_title, y_title)
    )
  }

  chain_levels <- paste("Chain", seq_len(ncol(mat)))
  jaspGraphsNg::jg_mcmc_density(
    chains          = mat,
    parameter_label = x_title %||% param,
    width           = as.integer(width),
    height          = as.integer(height)
  ) |>
    .jags_set_chain_color(chain_levels, color_scheme, show_legend) |>
    .jags_set_axes(x_title, y_title)
}

# ── 2. Marginal Histogram / Discrete Bar Plot ─────────────────────────────────

jags_plot_histogram <- function(draws, param,
                                aggregated = TRUE,
                                color_scheme = "colorblind",
                                show_legend = TRUE,
                                x_title = param,
                                y_title = "Counts",
                                width = 460L, height = 300L) {
  mat <- .jags_param_matrix(draws, param)
  n_chains <- ncol(mat)
  chain_levels <- paste("Chain", seq_len(n_chains))
  all_v <- as.numeric(mat)
  all_v <- all_v[is.finite(all_v)]
  if (length(all_v) == 0L) all_v <- 0.0
  uniq_v <- sort(unique(all_v))

  if (length(uniq_v) <= 25L && length(uniq_v) > 0L) {
    u_labels <- format(uniq_v, trim = TRUE, scientific = FALSE)
    if (isTRUE(aggregated)) {
      cnts <- vapply(uniq_v, function(u) sum(all_v == u), integer(1L))
      return(
        jaspGraphsNg::jg_frequency_bar(
          categories = u_labels, counts = cnts,
          category_order = u_labels,
          category_label = x_title %||% param, y_label = y_title %||% "Counts",
          width = as.integer(width), height = as.integer(height)
        ) |> .jags_set_axes(x_title, y_title)
      )
    }
    df <- do.call(rbind, lapply(seq_len(n_chains), function(ci) {
      vc <- mat[, ci]
      vc <- vc[is.finite(vc)]
      data.frame(
        val   = u_labels,
        count = vapply(uniq_v, function(u) sum(vc == u), integer(1L)),
        chain = rep(chain_levels[ci], length(uniq_v)),
        stringsAsFactors = FALSE
      )
    }))
    return(
      jaspGraphsNg::jg_frequency_bar(
        categories = df$val, counts = df$count, groups = df$chain,
        category_order = u_labels, group_order = chain_levels,
        category_label = x_title %||% param, y_label = y_title %||% "Counts",
        group_label = "Chain", position = "dodge",
        width = as.integer(width), height = as.integer(height)
      ) |>
        .jags_set_chain_color(chain_levels, color_scheme, show_legend) |>
        .jags_set_axes(x_title, y_title)
    )
  }

  edges <- jaspGraphsNg::jg_histogram_bin_edges(all_v, bin_width_type = "sturges")$edges
  if (isTRUE(aggregated)) {
    return(
      jaspGraphsNg::jg_histogram(
        values = all_v, breaks = edges,
        x_label = x_title %||% param, y_label = y_title %||% "Counts",
        density = FALSE, width = as.integer(width), height = as.integer(height)
      ) |> .jags_set_axes(x_title, y_title)
    )
  }

  b0 <- as.numeric(edges[-length(edges)])
  b1 <- as.numeric(edges[-1L])
  df <- do.call(rbind, lapply(seq_len(n_chains), function(ci) {
    data.frame(
      bin_start = b0, bin_end = b1,
      count     = as.integer(.jags_bin_counts(mat[, ci], edges)),
      chain     = rep(chain_levels[ci], length(b0)),
      stringsAsFactors = FALSE
    )
  }))
  x_lbl <- if (!is.null(x_title) && nzchar(x_title)) x_title else NULL
  y_lbl <- if (!is.null(y_title) && nzchar(y_title)) y_title else NULL
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(chain_levels, palette_name = color_scheme)
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.50, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = x_lbl,
                                 scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      x2    = jaspGraphsNg::vl_field("bin_end"),
      y     = jaspGraphsNg::vl_q("count", stack = NULL, title = y_lbl),
      color = jaspGraphsNg::vl_n(
        "chain", title = "Chain", sort = chain_levels, scale = col_scale,
        legend = if (isTRUE(show_legend)) jaspGraphsNg::vl_legend(title = "Chain") else NULL
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".4f", title = "Bin start"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".4f", title = "Bin end"),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Counts")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── 3. Trace Plot (`jaspGraphsNg::jg_trace_plot`) ─────────────────────────────

jags_plot_trace <- function(draws, param,
                            color_scheme = "colorblind",
                            show_legend = TRUE,
                            width = 480L, height = 280L) {
  mat <- .jags_param_matrix(draws, param)
  jaspGraphsNg::jg_trace_plot(
    chains = mat, parameter_label = param, x_label = "Iteration",
    width = as.integer(width), height = as.integer(height)
  ) |> .jags_set_chain_color(paste("Chain", seq_len(ncol(mat))), color_scheme, show_legend)
}

# ── 4. Autocorrelation Plot (`jb_mcmc_diagnostics` + `jg_acf_pacf` / `jg_mcmc_autocorr` / `jg_curve_with_bands`) ─

jags_plot_autocor <- function(draws, param,
                              max_lags = 20L,
                              plot_type = c("lines", "bars"),
                              color_scheme = "colorblind",
                              show_legend = TRUE,
                              width = 480L, height = 300L) {
  plot_type <- match.arg(plot_type)
  mat <- .jags_param_matrix(draws, param)
  n_chains <- ncol(mat)
  eff_lags <- max(1L, min(as.integer(max_lags), max(1L, nrow(mat) - 1L)))
  chain_levels <- paste("Chain", seq_len(n_chains))

  if (identical(plot_type, "bars")) {
    if (n_chains == 1L) {
      acf_df <- jaspBayesNg::jb_mcmc_diagnostics(mat, max_lag = eff_lags)$acf
      acf_v <- as.numeric(acf_df$acf)
      acf_v[!is.finite(acf_v)] <- 0.0
      return(
        jaspGraphsNg::jg_acf_pacf(
          lags = acf_df$lag, values = acf_v,
          y_title = "Autocorrelation", x_title = "Lag",
          show_ci = FALSE, style = "bar",
          width = as.integer(width), height = as.integer(height)
        )
      )
    }
    return(
      jaspGraphsNg::jg_mcmc_autocorr(
        chains = mat, parameter_label = param, max_lag = eff_lags,
        width = as.integer(width), height = as.integer(height)
      ) |> .jags_set_chain_color(chain_levels, color_scheme, show_legend)
    )
  }

  acf_df <- jaspBayesNg::jb_mcmc_diagnostics(mat, max_lag = eff_lags)$acf
  acf_df$acf[!is.finite(acf_df$acf)] <- 0.0
  acf_df$chain <- chain_levels[acf_df$chain]

  jaspGraphsNg::jg_curve_with_bands(
    df          = acf_df,
    x           = "lag",
    y           = "acf",
    group       = "chain",
    hlines      = 0.0,
    x_label     = "Lag",
    y_label     = "Autocorrelation",
    group_label = "Chain",
    group_order = chain_levels,
    x_scale     = jaspGraphsNg::vl_scale(domain = c(0L, eff_lags), zero = FALSE),
    y_scale     = jaspGraphsNg::vl_scale(
      domain = c(min(-0.1, min(acf_df$acf) - 0.05), max(1.0, max(acf_df$acf) + 0.05)),
      zero   = FALSE
    ),
    width       = as.integer(width),
    height      = as.integer(height),
    show_legend = isTRUE(show_legend)
  ) |> .jags_set_chain_color(chain_levels, color_scheme, show_legend)
}

# ── 5. Bivariate Scatter Matrix (`jg_scatter` / `jg_contour_plot` / 2D heatmap) ─

.jags_kde2d <- function(x, y, n = 32L) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) return(NULL)
  hx <- jaspGraphsNg::jg_bw_nrd0(x)
  hy <- jaspGraphsNg::jg_bw_nrd0(y)
  if (!is.finite(hx) || hx <= 0 || !is.finite(hy) || hy <= 0) return(NULL)
  if (length(x) > 4000L) {
    keep_idx <- unique(as.integer(round(seq(1L, length(x), length.out = 4000L))))
    x <- x[keep_idx]; y <- y[keep_idx]
  }
  gx <- seq(min(x) - 1.5 * hx, max(x) + 1.5 * hx, length.out = as.integer(n))
  gy <- seq(min(y) - 1.5 * hy, max(y) + 1.5 * hy, length.out = as.integer(n))
  z <- tcrossprod(stats::dnorm(outer(gx, x, "-") / hx), stats::dnorm(outer(gy, y, "-") / hy)) / (length(x) * hx * hy)
  list(x = gx, y = gy, z = z)
}

.jags_bivariate_cell <- function(x, y, param_x, param_y,
                                 offdiag_type = c("hexagon", "contour"),
                                 color_scheme = "colorblind",
                                 x_title = NULL, y_title = NULL,
                                 cell_size = 180L) {
  offdiag_type <- match.arg(offdiag_type)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  cont_scheme <- jaspGraphsNg::jg_resolve_continuous_scheme(color_scheme)

  if (length(x) < 4L || diff(range(x)) <= 0 || diff(range(y)) <= 0) {
    if (length(x) == 0L) { x <- 0.0; y <- 0.0 }
    if (length(x) > 1000L) {
      keep <- as.integer(round(seq(1L, length(x), length.out = 1000L)))
      x <- x[keep]; y <- y[keep]
    }
    return(
      jaspGraphsNg::jg_scatter(
        x = x, y = y, x_label = x_title %||% param_x, y_label = y_title %||% param_y,
        selectable = FALSE, width = as.integer(cell_size), height = as.integer(cell_size)
      ) |> .jags_set_axes(x_title, y_title)
    )
  }

  if (identical(offdiag_type, "contour")) {
    kd2 <- .jags_kde2d(x, y, n = 32L)
    if (!is.null(kd2) && max(kd2$z) > min(kd2$z)) {
      grid_df <- data.frame(
        x = rep(kd2$x, times = length(kd2$y)),
        y = rep(kd2$y, each = length(kd2$x)),
        z = as.numeric(kd2$z)
      )
      sp_c <- tryCatch(
        jaspGraphsNg::jg_contour_plot(
          grid_df = grid_df, x_label = x_title %||% param_x, y_label = y_title %||% param_y,
          z_label = "Density", levels = 8L,
          show_heatmap = FALSE, show_lines = TRUE, show_labels = FALSE,
          color_scheme = cont_scheme, width = as.integer(cell_size), height = as.integer(cell_size)
        ) |> .jags_set_axes(x_title, y_title, strip_color_legend = TRUE),
        error = function(e) NULL
      )
      if (!is.null(sp_c)) return(sp_c)
    }
  }

  # 2D binned density heatmap ("hexagon" mode — zero hexbin dependency, zoom-safe Vega-Lite v6)
  nb <- 20L
  rx <- range(x); ry <- range(y)
  ex <- seq(rx[1L], rx[2L], length.out = nb + 1L)
  ey <- seq(ry[1L], ry[2L], length.out = nb + 1L)
  ix <- findInterval(x, ex, rightmost.closed = TRUE, all.inside = TRUE)
  iy <- findInterval(y, ey, rightmost.closed = TRUE, all.inside = TRUE)
  cnts <- tabulate((iy - 1L) * nb + ix, nbins = nb * nb)
  nz <- which(cnts > 0L)
  gy_i <- ((nz - 1L) %/% nb) + 1L
  gx_i <- ((nz - 1L) %% nb) + 1L
  df_hex <- data.frame(
    x0 = ex[gx_i], x1 = ex[gx_i + 1L], y0 = ey[gy_i], y1 = ey[gy_i + 1L],
    count = as.integer(cnts[nz]), density = as.numeric(cnts[nz]) / length(x)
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
      color = jaspGraphsNg::vl_q("density", scale = jaspGraphsNg::vl_scale(scheme = cont_scheme), legend = NULL),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x0:Q", format = ".3f", title = paste0(param_x, " (low)")),
        jaspGraphsNg::vl_tooltip("y0:Q", format = ".3f", title = paste0(param_y, " (low)")),
        jaspGraphsNg::vl_tooltip("count:Q", format = "d", title = "Draws"),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(cell_size), height = as.integer(cell_size))
}

jags_plot_bivariate_matrix <- function(draws, all_params,
                                       diag_type = c("density", "histogram"),
                                       offdiag_type = c("hexagon", "contour"),
                                       color_scheme = "colorblind") {
  diag_type <- match.arg(diag_type)
  offdiag_type <- match.arg(offdiag_type)
  n_p <- length(all_params)
  cell_size <- max(130L, min(200L, as.integer(round(620 / n_p))))
  diag_fn <- if (identical(diag_type, "density")) jags_plot_density else jags_plot_histogram

  row_specs <- lapply(seq_len(n_p), function(i) {
    cells <- lapply(seq_len(n_p), function(j) {
      xt <- if (i == n_p) all_params[j] else NULL
      yt <- if (j == 1L) all_params[i] else NULL
      if (i == j) {
        diag_fn(draws, all_params[j], aggregated = TRUE, color_scheme = color_scheme,
                show_legend = FALSE, x_title = xt, y_title = yt, width = cell_size, height = cell_size)
      } else {
        .jags_bivariate_cell(
          x = as.numeric(draws[, , all_params[j]]), y = as.numeric(draws[, , all_params[i]]),
          param_x = all_params[j], param_y = all_params[i],
          offdiag_type = offdiag_type, color_scheme = color_scheme,
          x_title = xt, y_title = yt, cell_size = cell_size
        )
      }
    })
    jaspGraphsNg::vl_hconcat(cells, spacing = 8L)
  })

  spec <- jaspGraphsNg::vl_vconcat(row_specs, spacing = 8L) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent", color = "independent")
  total_px <- as.integer(n_p * cell_size + max(0L, n_p - 1L) * 20L + 60L)
  list(spec = spec, width = total_px, height = total_px)
}

# ── 6. Stacked Density (Ridgeline) Plot for Customizable Inference ────────────

jags_plot_stacked_density <- function(dens_df, params_unicode, param_title,
                                      ribbon_df = NULL,
                                      overlay_obj = NULL,
                                      width = 460L, height = NULL) {
  n_p <- length(params_unicode)
  eff_h <- if (!is.null(height)) as.integer(height) else as.integer(max(260L, min(900L, 180L + 42L * n_p)))

  all_x <- dens_df$x[is.finite(dens_df$x)]
  if (!is.null(overlay_obj) && is.list(overlay_obj) && is.data.frame(overlay_obj$df)) {
    if (identical(overlay_obj$kind, "density")) {
      all_x <- c(all_x, overlay_obj$df$x[is.finite(overlay_obj$df$x)])
    } else if (identical(overlay_obj$kind, "histogram")) {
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
    labelExpr = jaspGraphsNg::jg_build_label_expr(params_unicode),
    grid = FALSE, ticks = FALSE, domain = FALSE, title = "Density"
  )

  x_enc <- function(field = "x") jaspGraphsNg::vl_q(field, title = param_title, scale = x_scale)
  y_enc <- function(field = "y1") jaspGraphsNg::vl_q(field, title = "Density", scale = y_scale, axis = y_axis)

  layers <- list(
    jaspGraphsNg::vl_chart(data.frame(y0 = as.numeric(seq.int(0L, n_p - 1L)))) |>
      jaspGraphsNg::vl_mark_rule(opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = y_enc("y0"))
  )

  if (!is.null(ribbon_df) && is.data.frame(ribbon_df) && nrow(ribbon_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ribbon_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.38, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc("x"), y = y_enc("y0"), y2 = jaspGraphsNg::vl_field("y1"),
        detail = jaspGraphsNg::vl_n("param")
      )
  }

  if (!is.null(overlay_obj) && is.list(overlay_obj) && is.data.frame(overlay_obj$df) && nrow(overlay_obj$df) > 0L) {
    if (identical(overlay_obj$kind, "histogram")) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(overlay_obj$df) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.38, strokeWidth = 0.8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = x_enc("x0"), x2 = jaspGraphsNg::vl_field("x1"),
          y = y_enc("y0"), y2 = jaspGraphsNg::vl_field("y1"),
          detail = jaspGraphsNg::vl_n("param")
        )
    } else if (identical(overlay_obj$kind, "density")) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(overlay_obj$df) |>
        jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.4, opacity = 0.85, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = x_enc("x"), y = y_enc("y1"),
          detail = jaspGraphsNg::vl_n("param"), order = jaspGraphsNg::vl_q("ord")
        )
    }
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dens_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc("x"), y = y_enc("y1"),
      detail = jaspGraphsNg::vl_n("param"), order = jaspGraphsNg::vl_q("ord"),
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
