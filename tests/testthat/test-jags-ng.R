# 4-Layer Test Suite for `jaspJagsNg` (JAGS 5.0.3 + rjags 5-6 + runjags 2.3.1-1 + coda):
#   Layer 0: jasp_check() static QML/manifest/options/enum validation + hygiene checks
#   Layer 1: Direct numerical parity against rjags::jags.model() + coda.samples() + dic.samples()
#            (normal-mean, linear regression, dotted params, userData/inits, prior-only, 1-chain,
#            errors, live output_dataset + DataNode Arrow sidecar, cancellation, runjags rjags-mode)
#   Layer 2: Step DAG & local disk CAS warm hits (seeded MCMC + DIC + per-tab customInference;
#            unseeded runs fresh every time!)
#   Layer 3: D11 `_end` encoded dataset (spaces/punctuation/#/Unicode + non-alphabetical factor
#            order + 0/1 factor), QML {types, value} envelopes, expect_valid_document(),
#            expect_no_leaked_tokens(check_ids = TRUE), AND strict Node vega-lite@6.5.0 + vega.parse()
#            compile verification across ALL plot families!

.collect_plot_nodes <- function(nodes) {
  out <- list()
  for (n in unclass(nodes)) {
    if (identical(n$type, "plot") && identical(n$kind, "vega_lite")) {
      out[[length(out) + 1L]] <- n
    } else if (identical(n$type, "section") && is.list(n$children)) {
      out <- c(out, .collect_plot_nodes(n$children))
    }
  }
  out
}

.row_by_param <- function(tbl, param) {
  for (r in unclass(tbl$rows)) {
    if (identical(as.character(r$parameter), as.character(param))) return(r)
  }
  NULL
}

.row_by_metric <- function(tbl, metric) {
  for (r in unclass(tbl$rows)) {
    if (identical(as.character(r$metric), as.character(metric))) return(r)
  }
  NULL
}

.find_vl6_node_modules <- function() {
  cand_roots <- unique(c(
    normalizePath(file.path(getwd(), "..", "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    "/home/sp42/jasp-desktop/web/node_modules/.pnpm"
  ))
  for (rt in cand_roots) {
    if (!dir.exists(rt)) next
    dirs <- list.dirs(rt, full.names = TRUE, recursive = FALSE)
    vl6 <- dirs[grepl("^vega-lite@6\\.", basename(dirs))]
    if (length(vl6) > 0L) {
      nm_dir <- file.path(vl6[1L], "node_modules")
      if (file.exists(file.path(nm_dir, "vega-lite", "build", "index.js")) &&
          file.exists(file.path(nm_dir, "vega", "index.js"))) {
        return(nm_dir)
      }
    }
  }
  NULL
}

.compile_vl6_specs <- function(plot_nodes) {
  nm_dir <- .find_vl6_node_modules()
  testthat::skip_if(is.null(nm_dir), "Node vega-lite@6.x not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node binary not found")

  spec_file <- tempfile("jags_vl6_specs_", fileext = ".jsonl")
  on.exit(unlink(spec_file), add = TRUE)
  lines <- vapply(plot_nodes, function(p) {
    jaspNg::jasp_to_json(list(id = p$id, title = p$title, spec = p$spec))
  }, character(1L))
  writeLines(lines, spec_file, useBytes = TRUE)

  vl_js <- file.path(nm_dir, "vega-lite", "build", "index.js")
  vg_js <- file.path(nm_dir, "vega", "index.js")
  js_code <- paste(
    'import fs from "fs";',
    sprintf('const vl = await import(%s);', jsonlite::toJSON(vl_js, auto_unbox = TRUE)),
    sprintf('const vega = await import(%s);', jsonlite::toJSON(vg_js, auto_unbox = TRUE)),
    'const raw = fs.readFileSync(process.argv[2], "utf8").trim();',
    'const items = raw ? raw.split(/\\r?\\n/).map(l => JSON.parse(l)) : [];',
    'let errs = 0, warns = 0, results = [];',
    'for (const it of items) {',
    '  let w = 0, e = 0, msgs = [];',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { w++; warns++; msgs.push("WARN:" + a.join(" ")); },',
    '    error: (...a) => { e++; errs++; msgs.push("ERR:" + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    const legends = Array.isArray(compiled.spec.legends) ? compiled.spec.legends.length : 0;',
    '    results.push({ id: it.id, warnings: w, errors: e, legends, msgs });',
    '  } catch (ex) {',
    '    errs++;',
    '    results.push({ id: it.id, warnings: w, errors: e + 1, legends: 0, msgs: [...msgs, "EX:" + ex.message] });',
    '  }',
    '}',
    'console.log(JSON.stringify({ total: items.length, errors: errs, warnings: warns, results }));',
    sep = "\n"
  )

  script_file <- tempfile("jags_vl6_check_", fileext = ".mjs")
  on.exit(unlink(script_file), add = TRUE)
  writeLines(js_code, script_file, useBytes = TRUE)

  out_lines <- system2(node_bin, args = c(script_file, spec_file), stdout = TRUE, stderr = TRUE)
  status <- attr(out_lines, "status")
  if (!is.null(status) && status != 0L) {
    stop(paste("Node VL6 compile failed:", paste(out_lines, collapse = "\n")), call. = FALSE)
  }
  jsonlite::fromJSON(paste(out_lines, collapse = "\n"), simplifyVector = FALSE)
}

# Helper: run raw reference rjags::jags.model() + adapt() + coda.samples() + dic.samples()
.ref_rjags_run <- function(model_str, dat, params, n_chains, burnin, samples, thin, seed, compute_dic = TRUE) {
  rjags::load.module("glm", quiet = TRUE)
  rjags::load.module("dic", quiet = TRUE)
  make_inits <- function() {
    lapply(seq_len(n_chains), function(i) {
      list(.RNG.name = "base::Wichmann-Hill", .RNG.seed = as.integer(floor(stats::runif(1L, 1.0, 2147483647.0))))
    })
  }
  jaspNg::jasp_with_seed(as.integer(seed), {
    inits <- make_inits()
    con <- textConnection(model_str, open = "r", local = TRUE)
    on.exit(try(close(con), silent = TRUE), add = TRUE)
    m <- rjags::jags.model(con, data = dat, inits = inits, n.chains = n_chains, n.adapt = 0L, quiet = TRUE, n.threads = 1L)
    rjags::adapt(m, n.iter = burnin, by = 0L, progress.bar = "none", end.adaptation = TRUE)
    s <- rjags::coda.samples(m, variable.names = c("deviance", params), n.iter = samples, thin = thin, by = 0L, progress.bar = "none")
    sm <- summary(s, quantiles = c(0.025, 0.5, 0.975))
    neff <- coda::effectiveSize(s)
    rhat <- coda::gelman.diag(s, autoburnin = FALSE)
    list(summary = sm, neff = neff, rhat = rhat, samples = s)
  }) -> main_ref

  dic_ref <- NULL
  if (isTRUE(compute_dic) && n_chains >= 2L) {
    dic_ref <- jaspNg::jasp_with_seed(as.integer(seed), {
      inits <- make_inits()
      con <- textConnection(model_str, open = "r", local = TRUE)
      on.exit(try(close(con), silent = TRUE), add = TRUE)
      m <- rjags::jags.model(con, data = dat, inits = inits, n.chains = n_chains, n.adapt = 0L, quiet = TRUE, n.threads = 1L)
      rjags::adapt(m, n.iter = burnin, by = 0L, progress.bar = "none", end.adaptation = TRUE)
      d <- rjags::dic.samples(m, n.iter = samples, thin = thin, type = "pD", progress.bar = "none")
      md <- sum(as.numeric(d$deviance))
      pen <- sum(as.numeric(d$penalty))
      list(mean_deviance = md, penalty = pen, dic = md + pen)
    })
  }
  list(main = main_ref, dic = dic_ref)
}

# ── Layer 0: Static QML + Manifest + Options + Hygiene Gate ───────────────────

testthat::test_that("Layer 0: jasp_check() passes with 0 warnings and zero forbidden deps / FileSelector", {
  warns <- jaspNg::jasp_check(jaspJagsNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  desc_path <- system.file("DESCRIPTION", package = "jaspJagsNg")
  testthat::expect_true(nzchar(desc_path) && file.exists(desc_path))
  desc_txt <- paste(readLines(desc_path, warn = FALSE), collapse = "\n")
  for (forbidden in c("jaspBase", "jaspGraphs\\b", "ggplot2", "ggtext", "hexbin", "scales", "svglite", "gridExtra", "jaspResults")) {
    testthat::expect_false(
      grepl(forbidden, desc_txt, perl = TRUE),
      info = paste("Forbidden dependency matched in DESCRIPTION:", forbidden)
    )
  }

  qml_path <- file.path(jaspJagsNg::MODULE$ui_dir, "qml", "JAGS.qml")
  qml_txt <- paste(readLines(qml_path, warn = FALSE), collapse = "\n")
  testthat::expect_false(grepl("FileSelector", qml_txt, fixed = TRUE))
  testthat::expect_true(grepl("exportSamples", qml_txt, fixed = TRUE))
})

# ── Layer 1: Direct Numerical Parity vs raw rjags + coda + dic.samples ────────

testthat::test_that("Layer 1A: Normal-mean model matches raw rjags + coda + dic.samples exactly", {
  set.seed(2025)
  y_obs <- rnorm(35, mean = 3.2, sd = 1.4)
  df <- data.frame(y = y_obs)

  model_str <- "model {
    mu ~ dnorm(0, 0.01)
    tau ~ dgamma(0.1, 0.1)
    sigma <- 1 / sqrt(tau)
    for (i in 1:N) {
      y[i] ~ dnorm(mu, tau)
    }
  }"

  ref <- .ref_rjags_run(
    model_str = model_str,
    dat       = list(y = y_obs, N = length(y_obs)),
    params    = c("mu", "sigma", "tau"),
    n_chains  = 2L,
    burnin    = 100L,
    samples   = 300L,
    thin      = 1L,
    seed      = 42L
  )

  res <- jaspNg::jasp_test_run(
    JAGS,
    data = df,
    options = list(
      model = list(
        model         = model_str,
        modelOriginal = model_str,
        columns       = "y",
        parameters    = c("mu", "tau", "sigma")
      ),
      userData = list(
        list(levels = "Row 0", name = "Parameter", values = "N"),
        list(levels = "Row 0", name = "R Code",    values = "length(y)")
      ),
      monitoredParametersShown = c("mu", "sigma", "tau"),
      chains   = 2L,
      burnin   = 100L,
      samples  = 300L,
      thinning = 1L,
      setSeed  = TRUE,
      seed     = 42L,
      deviance = TRUE
    )
  )

  tbl <- res$table("mcmc_summary")
  for (p in c("deviance", "mu", "sigma", "tau")) {
    row <- .row_by_param(tbl, p)
    testthat::expect_false(is.null(row), info = paste("Missing row:", p))
    testthat::expect_equal(row$mean,       unname(ref$main$summary$statistics[p, "Mean"]),  tolerance = 1e-10)
    testthat::expect_equal(row$sd,         unname(ref$main$summary$statistics[p, "SD"]),    tolerance = 1e-10)
    testthat::expect_equal(row$median,     unname(ref$main$summary$quantiles[p, "50%"]),    tolerance = 1e-10)
    testthat::expect_equal(row$ci_lower,   unname(ref$main$summary$quantiles[p, "2.5%"]),   tolerance = 1e-10)
    testthat::expect_equal(row$ci_upper,   unname(ref$main$summary$quantiles[p, "97.5%"]),  tolerance = 1e-10)
    testthat::expect_equal(row$rhat_point, unname(ref$main$rhat$psrf[p, 1L]),               tolerance = 1e-10)
    testthat::expect_equal(row$rhat_upper, unname(ref$main$rhat$psrf[p, 2L]),               tolerance = 1e-10)
    testthat::expect_identical(as.integer(row$neff), as.integer(ref$main$neff[p]))
  }

  # Statistical sanity check on posterior recovery
  mu_row <- .row_by_param(tbl, "mu")
  testthat::expect_lt(abs(mu_row$mean - mean(y_obs)), 0.5)

  # Exact DIC table parity against rjags::dic.samples()
  dic_tbl <- res$table("dic_table")
  testthat::expect_equal(.row_by_metric(dic_tbl, "Mean deviance")$value,            ref$dic$mean_deviance, tolerance = 1e-10)
  testthat::expect_equal(.row_by_metric(dic_tbl, "Penalty (pD)")$value,             ref$dic$penalty,       tolerance = 1e-10)
  testthat::expect_equal(.row_by_metric(dic_tbl, "Penalized deviance (DIC)")$value, ref$dic$dic,           tolerance = 1e-10)
})

testthat::test_that("Layer 1B: Linear regression with thinning=2 matches raw rjags + coda + dic.samples", {
  set.seed(77)
  n <- 40L
  x <- seq(-2, 2, length.out = n)
  y <- 1.5 + 2.2 * x + rnorm(n, 0, 0.7)
  df <- data.frame(x = x, y = y)

  model_str <- "model {
    alpha ~ dnorm(0, 0.01)
    beta  ~ dnorm(0, 0.01)
    tau   ~ dgamma(0.1, 0.1)
    sigma <- 1 / sqrt(tau)
    for (i in 1:N) {
      y[i] ~ dnorm(alpha + beta * x[i], tau)
    }
  }"

  ref <- .ref_rjags_run(
    model_str = model_str,
    dat       = list(x = x, y = y, N = n),
    params    = c("alpha", "beta", "sigma"),
    n_chains  = 2L,
    burnin    = 100L,
    samples   = 400L,
    thin      = 2L,
    seed      = 101L
  )

  res <- jaspNg::jasp_test_run(
    JAGS,
    data = df,
    options = list(
      model = model_str, # also verifies plain-string model input!
      userData = list(N = "length(y)"),
      monitoredParametersShown = c("alpha", "beta", "sigma"),
      chains   = 2L,
      burnin   = 100L,
      samples  = 400L,
      thinning = 2L,
      setSeed  = TRUE,
      seed     = 101L,
      deviance = TRUE
    )
  )

  tbl <- res$table("mcmc_summary")
  for (p in c("deviance", "alpha", "beta", "sigma")) {
    row <- .row_by_param(tbl, p)
    testthat::expect_false(is.null(row), info = paste("Missing row:", p))
    testthat::expect_equal(row$mean,       unname(ref$main$summary$statistics[p, "Mean"]),  tolerance = 1e-10)
    testthat::expect_equal(row$sd,         unname(ref$main$summary$statistics[p, "SD"]),    tolerance = 1e-10)
    testthat::expect_equal(row$median,     unname(ref$main$summary$quantiles[p, "50%"]),    tolerance = 1e-10)
    testthat::expect_equal(row$ci_lower,   unname(ref$main$summary$quantiles[p, "2.5%"]),   tolerance = 1e-10)
    testthat::expect_equal(row$ci_upper,   unname(ref$main$summary$quantiles[p, "97.5%"]),  tolerance = 1e-10)
    testthat::expect_equal(row$rhat_point, unname(ref$main$rhat$psrf[p, 1L]),               tolerance = 1e-10)
    testthat::expect_identical(as.integer(row$neff), as.integer(ref$main$neff[p]))
  }

  dic_tbl <- res$table("dic_table")
  testthat::expect_equal(.row_by_metric(dic_tbl, "Penalized deviance (DIC)")$value, ref$dic$dic, tolerance = 1e-10)

  # Check regression slope recovery
  testthat::expect_lt(abs(.row_by_param(tbl, "alpha")$mean - 1.5), 0.4)
  testthat::expect_lt(abs(.row_by_param(tbl, "beta")$mean  - 2.2), 0.4)
})

testthat::test_that("Layer 1C: Dotted parameter names, strict base-name filter, userData, R-code inits, empty dataset", {
  # Model with pi vs pi.hat and indexed theta.x[1:2] running with NO dataset columns (0-col df)
  model_str <- "model {
    pi ~ dbeta(1, 1)
    pi.hat ~ dbeta(2, 2)
    k ~ dbinom(pi, n)
    for (i in 1:2) {
      theta.x[i] ~ dnorm(0, 1)
    }
  }"

  empty_df <- data.frame(.unused = numeric(0))

  # 1. selectedParameters: monitor pi + pi.hat, show ONLY pi -> pi.hat MUST NOT leak!
  res1 <- jaspNg::jasp_test_run(
    JAGS,
    data = empty_df,
    options = list(
      model = list(
        model         = model_str,
        modelOriginal = model_str,
        columns       = list(),
        parameters    = c("pi", "pi.hat", "theta.x")
      ),
      userData = list(
        list(levels = c("Row 0", "Row 1"), name = "Parameter", values = c("k", "n")),
        list(levels = c("Row 0", "Row 1"), name = "R Code",    values = c("70", "100"))
      ),
      initialValues = list(
        list(levels = c("Row 1", "Row 2"), name = "Parameter", values = c("pi", "pi.hat")),
        list(levels = c("Row 1", "Row 2"), name = "R Code",    values = c("runif(1, 0.2, 0.8)", "..."))
      ),
      resultsFor               = "selectedParameters",
      monitoredParameters      = c("pi", "pi.hat"),
      monitoredParametersShown = "pi",
      chains   = 2L,
      burnin   = 100L,
      samples  = 300L,
      setSeed  = TRUE,
      seed     = 5L
    )
  )
  tbl1 <- res1$table("mcmc_summary")
  shown_p1 <- vapply(unclass(tbl1$rows), function(r) r$parameter, character(1L))
  testthat::expect_identical(shown_p1, "pi")
  # Beta(71, 31) posterior mean is 71/102 ~= 0.696
  testthat::expect_lt(abs(.row_by_param(tbl1, "pi")$mean - 71 / 102), 0.05)

  # 2. Show dotted + indexed parameters: pi.hat, theta.x[1], theta.x[2]
  res2 <- jaspNg::jasp_test_run(
    JAGS,
    data = empty_df,
    options = list(
      model = model_str,
      userData = list(k = "70", n = "100"),
      monitoredParametersShown = c("pi.hat", "theta.x"),
      chains  = 2L,
      burnin  = 100L,
      samples = 250L,
      setSeed = TRUE,
      seed    = 9L
    )
  )
  tbl2 <- res2$table("mcmc_summary")
  shown_p2 <- vapply(unclass(tbl2$rows), function(r) r$parameter, character(1L))
  testthat::expect_true(all(c("pi.hat", "theta.x[1]", "theta.x[2]") %in% shown_p2))
})

testthat::test_that("Layer 1D: Prior-only, single chain, empty model, missing monitor, errors, runjags in-process, live output_dataset, cancellation", {
  empty_df <- data.frame(.unused = numeric(0))

  # 1. Empty model -> clean empty table
  r_empty <- jaspNg::jasp_test_run(JAGS, data = empty_df, options = list())
  testthat::expect_length(unclass(r_empty$table("mcmc_summary")$rows), 0L)

  # 2. Missing monitoredParametersShown -> warning footnote
  r_nomon <- jaspNg::jasp_test_run(
    JAGS,
    data = empty_df,
    options = list(model = "model { theta ~ dbeta(1, 1) }")
  )
  fns_nomon <- vapply(unclass(r_nomon$table("mcmc_summary")$footnotes), function(f) f$text, character(1L))
  testthat::expect_true(any(grepl("show output", fns_nomon, ignore.case = TRUE)))

  # 3. Prior-only + deviance=TRUE -> prior & deviance footnotes, zero crash
  r_prior <- jaspNg::jasp_test_run(
    JAGS,
    data = empty_df,
    options = list(
      model = "model { theta ~ dbeta(2, 2) }",
      monitoredParametersShown = "theta",
      chains   = 2L,
      burnin   = 50L,
      samples  = 150L,
      setSeed  = TRUE,
      seed     = 11L,
      deviance = TRUE
    )
  )
  fns_prior <- vapply(unclass(r_prior$table("mcmc_summary")$footnotes), function(f) f$text, character(1L))
  testthat::expect_true(any(grepl("No data was supplied", fns_prior, fixed = TRUE)))
  testthat::expect_true(any(grepl("Deviance cannot be computed without data", fns_prior, fixed = TRUE)))

  # 4. Single chain + deviance + bar ACF (exercises jg_acf_pacf) + live workspace output_dataset (via legacy alias actualExporter!)
  r_1c <- jaspNg::jasp_test_run(
    JAGS,
    data = empty_df,
    options = list(
      model = "model { theta ~ dbeta(1, 1); k ~ dbinom(theta, n) }",
      userData = list(k = "7", n = "10"),
      monitoredParametersShown = "theta",
      chains          = 1L,
      burnin          = 50L,
      samples         = 120L,
      setSeed         = TRUE,
      seed            = 12L,
      deviance        = TRUE,
      autoCorPlot     = TRUE,
      autoCorPlotType = "bars",
      autoCorPlotLags = 10L,
      actualExporter  = TRUE,
      exportSamplesTitle = "My Posterior Draws"
    )
  )
  row_theta <- .row_by_param(r_1c$table("mcmc_summary"), "theta")
  testthat::expect_null(row_theta$rhat_point)
  testthat::expect_null(row_theta$rhat_upper)
  fns_1c <- vapply(unclass(r_1c$table("mcmc_summary")$footnotes), function(f) f$text, character(1L))
  testthat::expect_true(any(grepl("only one chain", fns_1c, fixed = TRUE)))

  # Verify live output_dataset + DataNode Arrow IPC sidecar
  ds_out <- r_1c$output_dataset("mcmc_samples")
  testthat::expect_equal(nrow(ds_out), 120L)
  testthat::expect_true(all(c("chain", "iteration", "deviance", "theta") %in% names(ds_out)))
  testthat::expect_equal(mean(ds_out$theta), row_theta$mean, tolerance = 1e-10)
  dnode <- r_1c$data("mcmc_draws_data")
  testthat::expect_true(nzchar(dnode$dataRef))

  # 5. Model runtime error + bracket mismatch diagnostics captured cleanly
  r_err <- jaspNg::jasp_test_run(
    JAGS,
    data = data.frame(y = rnorm(10)),
    options = list(
      model = "model {\n mu ~ dnorm(0, 1)\n for (i in 1:unknown_n) {\n y[i] ~ dnorm(mu, 1)\n }\n",
      monitoredParametersShown = "mu",
      chains = 2L, burnin = 20L, samples = 50L, setSeed = TRUE, seed = 1L
    )
  )
  err_node <- r_err$node("jags_model_error")
  testthat::expect_identical(err_node$level, "error")
  testthat::expect_true(grepl("more '\\{' than '\\}'", err_node$content))

  # 6. Cooperative cancellation aborts cleanly
  cancel_caught <- tryCatch({
    jaspNg::jasp_test_run(
      JAGS,
      data = empty_df,
      options = list(
        model = "model { theta ~ dbeta(1, 1) }",
        monitoredParametersShown = "theta",
        chains = 2L, burnin = 100L, samples = 200L, setSeed = TRUE, seed = 1L
      ),
      poll_cancel = function() TRUE
    )
    FALSE
  }, jasp_cancelled = function(cnd) TRUE)
  testthat::expect_true(cancel_caught)

  # 7. Verify runjags in-process method="rjags" works cleanly on JAGS 5.0.3 (zero external CLI lookup)
  rj <- suppressWarnings(runjags::run.jags(
    model       = "model { theta ~ dbeta(1, 1); k ~ dbinom(theta, n) }",
    monitor     = "theta",
    data        = list(k = 7, n = 10),
    inits       = list(list(theta = 0.5, .RNG.name = "base::Wichmann-Hill", .RNG.seed = 1L)),
    n.chains    = 1L,
    adapt       = 50L,
    burnin      = 50L,
    sample      = 100L,
    method      = "rjags",
    silent.jags = TRUE
  ))
  testthat::expect_s3_class(rj, "runjags")
  testthat::expect_equal(nrow(rj$mcmc[[1L]]), 100L)
})

# ── Layer 2: Step DAG & Local Disk CAS Warm Hits + Unseeded Freshness ─────────

testthat::test_that("Layer 2: Seeded MCMC & per-tab customInference hit CAS; unseeded runs fresh", {
  cas <- jaspNg::jasp_local_disk_cas(tempfile("jags_cas_"))
  set.seed(12)
  df <- data.frame(y = rnorm(25, 1.0, 0.8))
  model_str <- "model {
    mu ~ dnorm(0, 0.1)
    tau ~ dgamma(0.1, 0.1)
    for (i in 1:N) { y[i] ~ dnorm(mu, tau) }
  }"

  base_opts <- list(
    model = model_str,
    userData = list(N = "length(y)"),
    monitoredParametersShown = c("mu", "tau"),
    chains   = 2L,
    burnin   = 80L,
    samples  = 200L,
    thinning = 1L,
    setSeed  = TRUE,
    seed     = 33L,
    deviance = FALSE
  )

  # Cold run
  r1 <- jaspNg::jasp_test_run(JAGS, data = df, options = base_opts, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(r1$stats$hits, 0L)

  # Warm run 1: toggle plots + colorScheme + legend -> MCMC step hits CAS!
  opts_plots <- utils::modifyList(base_opts, list(
    densityPlot          = TRUE,
    histogramPlot        = TRUE,
    tracePlot            = TRUE,
    autoCorPlot          = TRUE,
    bivariateScatterPlot = TRUE,
    aggregatedChains     = FALSE,
    colorScheme          = "viridis"
  ))
  r2 <- jaspNg::jasp_test_run(JAGS, data = df, options = opts_plots, cache = cas, cas_threshold_ms = 0)
  testthat::expect_gte(r2$stats$hits, 1L)
  testthat::expect_equal(.row_by_param(r2$table("mcmc_summary"), "mu")$mean,
                         .row_by_param(r1$table("mcmc_summary"), "mu")$mean, tolerance = 1e-12)

  # Warm run 2: enable deviance -> MCMC hits CAS (1 hit), DIC computes & caches!
  r3 <- jaspNg::jasp_test_run(
    JAGS, data = df,
    options = utils::modifyList(base_opts, list(deviance = TRUE)),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(r3$stats$hits, 1L)
  testthat::expect_true("dic_table" %in% r3$node_ids)

  # Warm run 3: deviance=TRUE + change autoCorPlotType -> BOTH MCMC and DIC hit CAS (>= 2 hits)!
  r4 <- jaspNg::jasp_test_run(
    JAGS, data = df,
    options = utils::modifyList(base_opts, list(deviance = TRUE, autoCorPlot = TRUE, autoCorPlotType = "bars")),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(r4$stats$hits, 2L)

  # Warm run 4: per-tab customInference loop-outside-step caching (renaming/editing Tab 2 hits Tab 1!)
  tab_mu <- list(
    name = "Plot 1", parameter = "mu", plotsType = "stackedDensity",
    shadeIntervalInPlot = TRUE, plotInterval = "hdi", hdiLevel = 0.90,
    inferenceCi = TRUE, inferenceCiLevel = 0.95, inferenceHdi = TRUE, inferenceHdiLevel = 0.90
  )
  tab_tau <- list(
    name = "Plot 2", parameter = "tau", plotsType = "stackedDensity",
    shadeIntervalInPlot = TRUE, plotInterval = "ci", ciLevel = 0.95
  )
  r5 <- jaspNg::jasp_test_run(
    JAGS, data = df,
    options = utils::modifyList(base_opts, list(customInference = list(tab_mu, tab_tau))),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(r5$stats$hits, 1L) # MCMC hit

  # Rename Tab 1 UI label and change Tab 2 interval -> MCMC + Tab 1 BOTH hit CAS (>= 2 hits)!
  tab_mu_renamed <- utils::modifyList(tab_mu, list(name = "Renamed Mu Tab"))
  tab_tau_edited <- utils::modifyList(tab_tau, list(plotInterval = "manual", plotCustomLow = "0.2", plotCustomHigh = "2.5"))
  r6 <- jaspNg::jasp_test_run(
    JAGS, data = df,
    options = utils::modifyList(base_opts, list(customInference = list(tab_mu_renamed, tab_tau_edited))),
    cache = cas, cas_threshold_ms = 0
  )
  testthat::expect_gte(r6$stats$hits, 2L)

  # Unseeded runs (setSeed = FALSE) NEVER hit CAS and run fresh
  unseeded_opts <- utils::modifyList(base_opts, list(setSeed = FALSE))
  u1 <- jaspNg::jasp_test_run(JAGS, data = df, options = unseeded_opts, cache = cas, cas_threshold_ms = 0)
  u2 <- jaspNg::jasp_test_run(JAGS, data = df, options = unseeded_opts, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(u1$stats$hits, 0L)
  testthat::expect_equal(u2$stats$hits, 0L)
  testthat::expect_gte(u2$stats$misses_never, 1L)
})

# ── Layer 3: D11 `_end` Encoded Dataset + ALL Plot Modes + Strict VL 6.5.0 ────

testthat::test_that("Layer 3: D11 encoded dataset (spaces/punctuation/#/Unicode), zero leaked tokens, ALL plots pass Node VL 6.5.0", {
  set.seed(314)
  n <- 45L
  # Deliberately non-alphabetical factor order + spaces/punctuation/#/Unicode column names + 0/1 factor!
  grp_lvls <- c("High", "Low", "Mid")
  grp <- factor(rep(grp_lvls, each = 15L), levels = grp_lvls)
  means_true <- c(High = 4.0, Low = -1.5, Mid = 1.0)
  resp <- rnorm(n, mean = means_true[as.character(grp)], sd = 0.9)
  bin_fac <- factor(rep(c("0", "1"), length.out = n), levels = c("0", "1"))

  df_enc <- data.frame(
    `Response Score (ms)` = resp,
    `Group #1 (Ångström)` = grp,
    `Binary Flag [0/1]`   = bin_fac,
    check.names = FALSE
  )

  # Model referencing columns with spaces, parentheses, #, and Unicode + a discrete predictive node `k_pred` (bar plot!)
  model_str <- "model {
    for (g in 1:3) {
      mu[g]  ~ dnorm(0, 0.05)
      tau[g] ~ dgamma(0.5, 0.5)
    }
    p_bin ~ dbeta(2, 2)
    k_pred ~ dbinom(p_bin, 8)
    for (i in 1:N) {
      Response Score (ms)[i] ~ dnorm(mu[Group #1 (Ångström)[i]], tau[Group #1 (Ångström)[i]])
    }
  }"

  all_emitted_plots <- list()

  # Run A: Aggregated density/histogram + continuous & discrete bar + trace + ACF lines +
  #        bivariate (density + hexagon) + customInference (HDI shading + histogram overlay split by factor)
  #        with QML {types, value} envelopes & encoded = TRUE!
  res_a <- jaspNg::jasp_test_run(
    JAGS,
    data    = df_enc,
    encoded = TRUE,
    options = list(
      model = list(
        model         = model_str,
        modelOriginal = model_str,
        columns       = c("Response Score (ms)", "Group #1 (Ångström)"),
        parameters    = c("mu", "tau", "p_bin", "k_pred")
      ),
      userData = list(
        list(levels = "Row 0", name = "Parameter", values = "N"),
        list(levels = "Row 0", name = "R Code",    values = "length(`Response Score (ms)`)")
      ),
      monitoredParametersShown = list(
        types = list("unknown", "unknown", "unknown"),
        value = list("mu", "p_bin", "k_pred")
      ),
      chains                          = 2L,
      burnin                          = 100L,
      samples                         = 250L,
      setSeed                         = TRUE,
      seed                            = 77L,
      deviance                        = TRUE,
      colorScheme                     = "colorblind",
      aggregatedChains                = TRUE,
      legend                          = TRUE,
      densityPlot                     = TRUE,
      histogramPlot                   = TRUE,
      tracePlot                       = TRUE,
      autoCorPlot                     = TRUE,
      autoCorPlotLags                 = 15L,
      autoCorPlotType                 = "lines",
      bivariateScatterPlot            = TRUE,
      bivariateScatterDiagonalType    = "density",
      bivariateScatterOffDiagonalType = "hexagon",
      exportSamples                   = TRUE,
      exportSamplesTitle              = "Encoded JAGS Draws",
      customInference = list(
        list(
          name                               = "Plot 1",
          parameter                          = "mu",
          parameterSubset                    = "1:3",
          parameterOrder                     = "orderMean",
          plotsType                          = "stackedDensity",
          shadeIntervalInPlot                = TRUE,
          plotInterval                       = "hdi",
          hdiLevel                           = 90, # tests opt_ci percentage normalization!
          inferenceData                      = list(types = "scale", value = "Response Score (ms)"),
          dataSplit                          = list(types = "nominal", value = "Group #1 (Ångström)"),
          overlayGeomType                    = "histogram",
          overlayHistogramBinWidthType       = "sturges",
          overlayHistogramManualNumberOfBins = 15L,
          mean = TRUE, median = TRUE, mode = TRUE, sd = TRUE, rhat = TRUE, ess = TRUE,
          inferenceCi = TRUE, inferenceCiLevel = 0.95,
          inferenceHdi = TRUE, inferenceHdiLevel = 0.90,
          inferenceManual = TRUE, inferenceCustomLow = "-2", inferenceCustomHigh = "2"
        )
      )
    )
  )

  jaspNg::expect_valid_document(res_a$document)
  jaspNg::expect_no_leaked_tokens(res_a$document, check_ids = TRUE)

  # Confirm canonical non-alphabetical factor order preserved: High (idx 1) ~ 4.0, Low (idx 2) ~ -1.5, Mid (idx 3) ~ 1.0
  tbl_a <- res_a$table("mcmc_summary")
  testthat::expect_gt(.row_by_param(tbl_a, "mu[1]")$mean, 2.5)
  testthat::expect_lt(.row_by_param(tbl_a, "mu[2]")$mean, 0.0)
  testthat::expect_gt(.row_by_param(tbl_a, "mu[3]")$mean, 0.0)
  testthat::expect_lt(.row_by_param(tbl_a, "mu[3]")$mean, 2.5)

  # Confirm zero internal `jasp_col_` aliases leaked anywhere in JSON
  doc_json_a <- jaspNg::jasp_to_json(res_a$document)
  testthat::expect_false(grepl("jasp_col_", doc_json_a, fixed = TRUE))
  testthat::expect_false(grepl("jasp_zoom", doc_json_a, fixed = TRUE))

  all_emitted_plots <- c(all_emitted_plots, .collect_plot_nodes(res_a$document$nodes))

  # Run B: Per-chain (aggregatedChains = FALSE) density/histogram/discrete-bar + ACF bars +
  #        bivariate (histogram + contour) + customInference (CI & manual shading + density overlay +
  #        bad-split warning with 2-level binary factor vs 3-element mu!)
  res_b <- jaspNg::jasp_test_run(
    JAGS,
    data    = df_enc,
    encoded = TRUE,
    options = list(
      model = list(
        model         = model_str,
        modelOriginal = model_str,
        columns       = c("Response Score (ms)", "Group #1 (Ångström)"),
        parameters    = c("mu", "tau", "p_bin", "k_pred")
      ),
      userData = list(
        list(levels = "Row 0", name = "Parameter", values = "N"),
        list(levels = "Row 0", name = "R Code",    values = "length(`Response Score (ms)`)")
      ),
      monitoredParametersShown        = c("mu", "p_bin", "k_pred"),
      chains                          = 2L,
      burnin                          = 80L,
      samples                         = 200L,
      setSeed                         = TRUE,
      seed                            = 77L,
      colorScheme                     = "colorblind2",
      aggregatedChains                = FALSE,
      legend                          = TRUE,
      densityPlot                     = TRUE,
      histogramPlot                   = TRUE,
      tracePlot                       = TRUE,
      autoCorPlot                     = TRUE,
      autoCorPlotLags                 = 12L,
      autoCorPlotType                 = "bars",
      bivariateScatterPlot            = TRUE,
      bivariateScatterDiagonalType    = "histogram",
      bivariateScatterOffDiagonalType = "contour",
      customInference = list(
        list(
          name                = "Plot 1",
          parameter           = "mu",
          parameterSubset     = "1, 3",
          parameterOrder      = "orderMedian",
          plotsType           = "stackedDensity",
          shadeIntervalInPlot = TRUE,
          plotInterval        = "ci",
          ciLevel             = 0.95,
          inferenceData       = "Response Score (ms)",
          dataSplit           = "Group #1 (Ångström)",
          overlayGeomType     = "density"
        ),
        list(
          name                = "Plot 2",
          parameter           = "mu",
          parameterSubset     = "",
          parameterOrder      = "orderSubset",
          plotsType           = "stackedDensity",
          shadeIntervalInPlot = TRUE,
          plotInterval        = "manual",
          plotCustomLow       = "-1",
          plotCustomHigh      = "3",
          inferenceData       = "Response Score (ms)",
          dataSplit           = "Binary Flag [0/1]", # only 2 levels < 3 mu elements -> clean warning!
          overlayGeomType     = "density"
        )
      )
    )
  )

  jaspNg::expect_valid_document(res_b$document)
  jaspNg::expect_no_leaked_tokens(res_b$document, check_ids = TRUE)
  doc_json_b <- jaspNg::jasp_to_json(res_b$document)
  testthat::expect_false(grepl("jasp_col_", doc_json_b, fixed = TRUE))
  testthat::expect_false(grepl("jasp_zoom", doc_json_b, fixed = TRUE))
  # Verify bad-split warning carries decoded display name ("Binary Flag [0/1]")
  testthat::expect_true(grepl("Binary Flag \\[0/1\\]", doc_json_b))

  all_emitted_plots <- c(all_emitted_plots, .collect_plot_nodes(res_b$document$nodes))

  # Also add a 1-chain bar ACF plot (jg_acf_pacf) and gray/blue color schemes to compile gate
  res_c <- jaspNg::jasp_test_run(
    JAGS,
    data = data.frame(.unused = numeric(0)),
    options = list(
      model = "model { theta ~ dbeta(1, 1); k ~ dbinom(theta, n) }",
      userData = list(k = "7", n = "10"),
      monitoredParametersShown = "theta",
      chains = 1L, burnin = 40L, samples = 100L, setSeed = TRUE, seed = 3L,
      colorScheme = "blue",
      autoCorPlot = TRUE, autoCorPlotType = "bars", autoCorPlotLags = 8L,
      bivariateScatterPlot = TRUE # 1 param -> warning callout
    )
  )
  jaspNg::expect_valid_document(res_c$document)
  testthat::expect_true("bivariate_scatter_warning" %in% res_c$node_ids)
  all_emitted_plots <- c(all_emitted_plots, .collect_plot_nodes(res_c$document$nodes))

  # Strict Node vega-lite@6.5.0 + vega.parse() compilation check on ALL emitted plots!
  testthat::expect_gte(length(all_emitted_plots), 25L)
  vl6_report <- .compile_vl6_specs(all_emitted_plots)
  bad_msgs <- unlist(lapply(vl6_report$results, function(r) {
    if (r$errors > 0L || r$warnings > 0L) paste(r$id, paste(r$msgs, collapse = "; ")) else character(0)
  }))
  testthat::expect_equal(vl6_report$errors, 0L, info = paste(bad_msgs, collapse = "\n"))
  testthat::expect_equal(vl6_report$warnings, 0L, info = paste(bad_msgs, collapse = "\n"))

  # Verify multi-chain trace / ACF / per-chain plots emit real compiled legends (`legends >= 1`)
  trace_res <- Filter(function(r) grepl("^trace_", r$id), vl6_report$results)
  testthat::expect_gte(length(trace_res), 2L)
  for (tr in trace_res) {
    testthat::expect_gte(tr$legends, 1L, label = paste0(tr$id, "$legends"))
  }

  # Also check per-chain density, histogram, discrete bar, and multi-chain ACF plots from res_b have legends
  b_plot_ids <- vapply(.collect_plot_nodes(res_b$document$nodes), function(p) p$id, character(1L))
  b_multi_legend_ids <- grep("^(density|histogram|trace|autocor)_", b_plot_ids, value = TRUE)
  testthat::expect_gte(length(b_multi_legend_ids), 10L)
  b_res_list <- vl6_report$results[seq(
    from = length(.collect_plot_nodes(res_a$document$nodes)) + 1L,
    length.out = length(b_plot_ids)
  )]
  b_by_id <- stats::setNames(b_res_list, vapply(b_res_list, function(r) r$id, character(1L)))
  for (bid in b_multi_legend_ids) {
    testthat::expect_gte(b_by_id[[bid]]$legends, 1L, label = paste0("res_b:", bid, "$legends"))
  }
})
