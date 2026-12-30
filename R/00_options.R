# Typed QML options schemas for `jaspJagsNg` (1:1 parity with `inst/qml/JAGS.qml`).

#' Nested option schema for each tab in `TabView { name: "customInference" }`.
CustomInferenceItemSchema <- jaspNg::jasp_options(
  name                                   = jaspNg::opt_string(default = "Plot 1"),
  parameter                              = jaspNg::opt_string(default = ""),
  parameter_subset                       = jaspNg::opt_string(default = ""),
  inference_data                         = jaspNg::opt_var(default = NULL),
  data_split                             = jaspNg::opt_var(default = NULL),
  plots_type                             = jaspNg::opt_string(default = "stackedDensity"),
  parameter_order                        = jaspNg::opt_enum(
    c("orderMean", "orderMedian", "orderSubset"),
    default = "orderMean"
  ),
  shade_interval_in_plot                 = jaspNg::opt_bool(default = FALSE),
  plot_interval                          = jaspNg::opt_enum(
    c("ci", "hdi", "manual"),
    default = "ci"
  ),
  ci_level                               = jaspNg::opt_ci(default = 0.95),
  hdi_level                              = jaspNg::opt_ci(default = 0.95),
  plot_custom_low                        = jaspNg::opt_formula(default = 0.0, allow_inf = TRUE),
  plot_custom_high                       = jaspNg::opt_formula(default = 1.0, allow_inf = TRUE),
  overlay_geom_type                      = jaspNg::opt_enum(
    c("density", "histogram"),
    default = "density"
  ),
  overlay_histogram_bin_width_type       = jaspNg::opt_enum(
    c("sturges", "scott", "doane", "fd", "manual"),
    default = "sturges"
  ),
  overlay_histogram_manual_number_of_bins = jaspNg::opt_int(default = 30L, min = 3L, max = 10000L),
  mean                                   = jaspNg::opt_bool(default = TRUE),
  median                                 = jaspNg::opt_bool(default = TRUE),
  mode                                   = jaspNg::opt_bool(default = TRUE),
  sd                                     = jaspNg::opt_bool(default = TRUE),
  rhat                                   = jaspNg::opt_bool(default = TRUE),
  ess                                    = jaspNg::opt_bool(default = TRUE),
  inference_ci                           = jaspNg::opt_bool(default = FALSE),
  inference_ci_level                     = jaspNg::opt_ci(default = 0.95),
  inference_hdi                          = jaspNg::opt_bool(default = FALSE),
  inference_hdi_level                    = jaspNg::opt_ci(default = 0.95),
  inference_manual                       = jaspNg::opt_bool(default = FALSE),
  inference_custom_low                   = jaspNg::opt_formula(default = 0.0, allow_inf = TRUE),
  inference_custom_high                  = jaspNg::opt_formula(default = 1.0, allow_inf = TRUE),
  # Hidden/reserved Testing section controls in JAGS.qml
  savage_dickey                          = jaspNg::opt_bool(default = FALSE),
  savage_dickey_point                    = jaspNg::opt_formula(default = 0.0, allow_inf = TRUE),
  savage_dickey_prior_method             = jaspNg::opt_enum(
    c("sampling", "manualSavageDickey"),
    default = "sampling"
  ),
  savage_dickey_sampling_type            = jaspNg::opt_enum(
    c("normalKernel", "splines"),
    default = "normalKernel"
  ),
  savage_dickey_prior_height             = jaspNg::opt_formula(default = 0.0, allow_inf = TRUE),
  savage_dickey_posterior_method         = jaspNg::opt_enum(
    c("samplingPosteriorPoint", "normalApproximation"),
    default = "samplingPosteriorPoint"
  ),
  savage_dickey_posterior_sampling_type  = jaspNg::opt_enum(
    c("normalKernel", "splines"),
    default = "normalKernel"
  )
)

#' Top-level option schema for the `JAGS` analysis.
JAGSOptions <- jaspNg::jasp_options(
  model                              = jaspNg::opt_any(default = list(
    model         = "model{\n\n}",
    modelOriginal = "model{\n\n}",
    columns       = character(0),
    parameters    = character(0)
  )),
  monitored_parameters               = jaspNg::opt_vars(default = character(0)),
  monitored_parameters_shown         = jaspNg::opt_vars(default = character(0)),
  user_data                          = jaspNg::opt_any(default = list()),
  initial_values                     = jaspNg::opt_any(default = list()),
  color_scheme                       = jaspNg::opt_enum(
    c("colorblind", "colorblind2", "viridis", "blue", "gray"),
    default = "colorblind"
  ),
  aggregated_chains                  = jaspNg::opt_bool(default = TRUE),
  legend                             = jaspNg::opt_bool(default = TRUE),
  density_plot                       = jaspNg::opt_bool(default = FALSE),
  histogram_plot                     = jaspNg::opt_bool(default = FALSE),
  trace_plot                         = jaspNg::opt_bool(default = FALSE),
  auto_cor_plot                      = jaspNg::opt_bool(default = FALSE),
  auto_cor_plot_lags                 = jaspNg::opt_int(default = 20L, min = 1L, max = 100L),
  auto_cor_plot_type                 = jaspNg::opt_enum(c("lines", "bars"), default = "lines"),
  bivariate_scatter_plot             = jaspNg::opt_bool(default = FALSE),
  bivariate_scatter_diagonal_type    = jaspNg::opt_enum(c("density", "histogram"), default = "density"),
  bivariate_scatter_off_diagonal_type = jaspNg::opt_enum(c("hexagon", "contour"), default = "hexagon"),
  custom_inference                   = jaspNg::opt_list(
    default     = list(),
    item_schema = CustomInferenceItemSchema
  ),
  samples                            = jaspNg::opt_int(default = 2000L, min = 10L, max = 1000000000L),
  burnin                             = jaspNg::opt_int(default = 500L, min = 1L, max = 1000000000L),
  thinning                           = jaspNg::opt_int(default = 1L, min = 1L),
  chains                             = jaspNg::opt_int(default = 3L, min = 1L, max = 50L),
  results_for                        = jaspNg::opt_enum(
    c("allParameters", "selectedParameters"),
    default = "allParameters"
  ),
  set_seed                           = jaspNg::opt_bool(default = FALSE),
  seed                               = jaspNg::opt_int(default = 1L),
  deviance                           = jaspNg::opt_bool(default = FALSE),
  export_samples                     = jaspNg::opt_bool(default = FALSE, alias = "actualExporter"),
  export_samples_title               = jaspNg::opt_string(default = "JAGS MCMC Samples")
)
