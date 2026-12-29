# =============================================================================
# DATA INITIALIZATION & CONFIGURATION
#
# Functions for data object setup, configuration, and preprocessing.
# These prepare data objects for model fitting and handle data-specific
# configurations like unmappable effects.
#
# Functions: configure_data, get_var_y
# =============================================================================

# Configure data
#' @keywords internal
configure_data.rss_lambda <- function(data, params) {
  return(configure_data.default(data, params))
}

# Get variance of y
#' @keywords internal
get_var_y.rss_lambda <- function(data, ...) {
  return(1)
}

# =============================================================================
# MODEL INITIALIZATION & SETUP
#
# Functions for initializing model objects and setting up initial states.
# These create model matrices, initialize fitted values, and prepare
# the SuSiE model for iterative fitting.
#
# Functions: initialize_susie_model, initialize_fitted, validate_prior, track_ibss_fit
# =============================================================================

# Initialize SuSiE model
#' @keywords internal
initialize_susie_model.rss_lambda <- function(data, params, var_y, ...) {
  model <- initialize_matrices(data, params, var_y)
  update_derived_quantities.rss_lambda(data, params, model)
}

rss_lambda_design <- function(data, model) {
  eigen_R <- get_eigen_R(data, model)
  D <- eigen_R$values
  V <- eigen_R$vectors
  Vt <- t(V)
  Dinv <- compute_Dinv(model, data)
  list(sigma2 = model$sigma2, SinvRj = V %*% (Dinv * D * Vt),
       RjSinvRj = colSums(Vt * (Dinv * D^2 * Vt)))
}

# Initialize fitted values.
#' @keywords internal
initialize_fitted.rss_lambda <- function(data, mat_init) {
  return(list(Rz = as.vector(compute_Rv(data, colSums(mat_init$alpha * mat_init$mu)))))
}

# =============================================================================
# SINGLE EFFECT REGRESSION & ELBO
#
# Core functions for single effect regression computation and ELBO calculation.
# These handle the mathematical core of SuSiE including residual computation, SER
# statistics, posterior moments, and log-likelihood calculations for the ELBO.
#
# Functions: compute_residuals, compute_ser_statistics, SER_posterior_e_loglik,
# calculate_posterior_moments, compute_kl, get_ER2, Eloglik, loglik, neg_loglik
# =============================================================================

# Compute residuals for single effect regression
#' @keywords internal
compute_residuals.rss_lambda <- function(data, params, model, l, ...) {
  # Remove lth effect from fitted values (scaled by slot weight)
  sw_l <- get_slot_weight(model, l)
  Rz_without_l <- model$Rz - sw_l * effect_product(data, model, l)

  # Store unified residuals in model
  model$residuals         <- data$z - Rz_without_l
  model$fitted_without_l  <- Rz_without_l
  model$residual_variance <- 1  # RSS lambda uses normalized residual variance

  return(model)
}

# Compute SER statistics
#' @keywords internal
compute_ser_statistics.rss_lambda <- function(data, params, model, l, ...) {
  signal  <- as.vector(crossprod(model$SinvRj, model$residuals))
  shat2   <- 1 / model$RjSinvRj
  betahat <- signal * shat2

  # Optimization parameters
  optim_init   <- log(max(c(betahat^2 - shat2, 1e-6), na.rm = TRUE))
  optim_bounds <- c(-30, 15)
  optim_scale  <- "log"

  return(list(
    betahat      = betahat,
    shat2        = shat2,
    optim_init   = optim_init,
    optim_bounds = optim_bounds,
    optim_scale  = optim_scale
  ))
}

# SER posterior expected log-likelihood
#' @keywords internal
SER_posterior_e_loglik.rss_lambda <- function(data, params, model, l) {
  Eb     <- model$alpha[l, ] * model$mu[l, ]
  Eb2    <- model$alpha[l, ] * model$mu2[l, ]
  eigen_R <- get_eigen_R(data, model)
  V      <- eigen_R$vectors
  Dinv   <- compute_Dinv(model, data)
  rR     <- compute_Rv(data, model$residuals)
  SinvEb <- V %*% (Dinv * crossprod(V, Eb))

  return(-0.5 * (-2 * sum(rR * SinvEb) + sum(model$RjSinvRj * Eb2)))
}

# Calculate posterior moments for single effect regression
#' @keywords internal
calculate_posterior_moments.rss_lambda <- function(data, params, model, V, l, ...,
    ser_stats = compute_ser_statistics.rss_lambda(data, params, model, l)) {
  moments <- gaussian_ser_moments(ser_stats$betahat, ser_stats$shat2, V)
  store_ser_moments(model, l, moments)
}

# Hold the posterior and its projections fixed while optimizing sigma2.
rss_lambda_score <- function(data, model) {
  model <- precompute_rss_lambda_terms(data, model)
  eigen_R <- get_eigen_R(data, model)
  D <- eigen_R$values
  V <- eigen_R$vectors
  D2 <- D^2
  V2t <- t(V^2)
  Vtz <- get_Vtz(data, model)
  DVtz <- D * Vtz
  Vtzbar2 <- crossprod(V, model$zbar)^2
  ZV2 <- (model$Z %*% V)^2
  null_norm <- if (is.null(model$z_null_norm2)) data$z_null_norm2 else model$z_null_norm2

  function(sigma2, er2_only = FALSE) {
    d <- sigma2 * D + data$lambda
    Dinv <- inverse_spectrum(d)
    weights <- Dinv * D2
    zSinvz <- sum((Dinv * Vtz) * Vtz)
    if (data$lambda > 0) zSinvz <- zSinvz + null_norm / data$lambda
    term2 <- -2 * sum((V %*% (Dinv * DVtz)) * model$zbar)
    term3 <- sum(Vtzbar2 * weights)
    term4 <- sum(ZV2 %*% weights)
    term5 <- sum(colSums(V2t * weights) * model$diag_postb2)
    er2 <- zSinvz + term2 + term3 - term4 + term5
    if (er2_only) return(er2)

    # At lambda = 0 the null space is projected out.
    pos <- d[d > 0]
    -(length(pos) / 2) * log(2 * pi) - 0.5 * sum(log(pos)) - 0.5 * er2
  }
}

get_ER2.rss_lambda <- function(data, model) {
  rss_lambda_score(data, model)(model$sigma2, er2_only = TRUE)
}

Eloglik.rss_lambda <- function(data, model) {
  rss_lambda_score(data, model)(model$sigma2)
}

# Log-likelihood for RSS
#' @keywords internal
loglik.rss_lambda <- function(data, params, model, V, ser_stats, l = NULL, ...) {
  # Wakefield ABF using betahat/shat2 from ser_stats.
  lbf <- gaussian_ser_lbf(ser_stats$betahat, ser_stats$shat2, V)
  ser_res <- apply_ser_lbf(model, lbf, ser_stats$shat2, l)

  # Store in model if l is provided, otherwise return lbf_model for prior variance optimization
  if (!is.null(l)) {
    return(ser_res$model)
  } else {
    return(ser_res$lbf_model)
  }
}

#' @keywords internal
neg_loglik.rss_lambda <- function(data, params, model, V_param, ser_stats, ...) {
  # Convert parameter to V based on optimization scale (always log for RSS lambda)
  V <- exp(V_param)
  lbf_model <- loglik.rss_lambda(data, params, model, V, ser_stats)
  return(-lbf_model)
}

# =============================================================================
# MODEL UPDATES & FITTING
#
# Functions for iterative model updates and variance component estimation.
# These handle the dynamic aspects of model fitting including fitted value
# updates and variance component estimation.
#
# Functions: update_fitted_values, update_variance_components, update_derived_quantities
# =============================================================================

# Update fitted values
#' @keywords internal
update_fitted_values.rss_lambda <- function(data, params, model, l, ...) {
  # Add back lth effect (scaled by slot weight)
  sw_l <- get_slot_weight(model, l)
  model <- cache_effect_product(data, model, l)
  model$Rz <- model$fitted_without_l + sw_l * effect_product(data, model, l)
  return(model)
}

# Update model variance
#' @keywords internal
update_model_variance.rss_lambda <- function(data, params, model) {
  if (!isTRUE(params$estimate_residual_variance)) return(model)

  variance_result <- update_variance_components(data, params, model)
  model <- modifyList(model, variance_result)
  model$sigma2 <- min(max(model$sigma2, params$residual_variance_lowerbound),
                      params$residual_variance_upperbound)
  model <- update_derived_quantities(data, params, model)

  return(model)
}

# Update variance components
#' @keywords internal
#' @importFrom stats optimize
update_variance_components.rss_lambda <- function(data, params, model, ...) {
  if (!isTRUE(params$estimate_residual_variance)) return(list())

  upper_bound <- 1 - data$lambda
  objective <- rss_lambda_score(data, model)
  est_sigma2 <- optimize(objective, interval = c(1e-4, upper_bound),
                         maximum = TRUE)$maximum
  if (objective(est_sigma2) < objective(upper_bound))
    est_sigma2 <- upper_bound

  list(sigma2 = est_sigma2)
}

# Update derived quantities
#' @keywords internal
update_derived_quantities.rss_lambda <- function(data, params, model) {
  design <- data$lambda_design
  if (is.null(design) || !is.null(model$eigen_R) ||
      !identical(model$sigma2, design$sigma2))
    design <- rss_lambda_design(data, model)
  model$SinvRj <- design$SinvRj
  model$RjSinvRj <- design$RjSinvRj
  model
}

# =============================================================================
# OUTPUT GENERATION & POST-PROCESSING
#
# Functions for generating final results and summary statistics.
# These process fitted models into interpretable outputs including
# credible sets, variable names, and fitted values.
#
# Functions: get_scale_factors, get_intercept, get_fitted, get_cs,
# get_variable_names, get_zscore
# =============================================================================

# Get scale factors
#' @keywords internal
get_scale_factors.rss_lambda <- function(data, params) {
  return(rep(1, data$p))
}

# Get intercept
#' @keywords internal
get_intercept.rss_lambda <- function(data, params, model, ...) {
  return(data$intercept_value)
}

# Get fitted values
#' @keywords internal
get_fitted.rss_lambda <- function(data, params, model, ...) {
  return(get_fitted.default(data, params, model, ...))
}

# Get credible sets
#' @keywords internal
get_cs.rss_lambda <- function(data, params, model, ...) {
  if (is.null(params$coverage) || is.null(params$min_abs_corr)) {
    return(NULL)
  }

  if (!is.null(data$X)) {
    return(susie_get_cs(model,
                        X               = data$X,
                        coverage        = params$coverage,
                        min_abs_corr    = params$min_abs_corr, median_abs_corr = params$median_abs_corr,
                        n_purity        = params$n_purity,
                        cs_extension_corr = params$cs_extension_corr))
  }

  return(susie_get_cs(model,
                      Xcorr           = safe_cov2cor(data$R),
                      check_symmetric = FALSE,
                      coverage        = params$coverage,
                      min_abs_corr    = params$min_abs_corr, median_abs_corr = params$median_abs_corr,
                      n_purity        = params$n_purity,
                      cs_extension_corr = params$cs_extension_corr))
}

# Get variable names
#' @keywords internal
get_variable_names.rss_lambda <- function(data, model, ...) {
  return(assign_names(data, model, names(data$z)))
}

# Get univariate z-scores
#' @keywords internal
get_zscore.rss_lambda <- function(data, params, model, ...) {
  return(get_zscore.default(data, params, model))
}

# Clean up model object for RSS lambda data
#' @keywords internal
cleanup_model.rss_lambda <- function(data, params, model, ...) {
  # Remove common fields
  model <- cleanup_model.default(data, params, model, ...)

  # Remove RSS-lambda-specific temporary fields
  rss_fields <- c("SinvRj", "RjSinvRj", "Rz", "Z", "zbar", "diag_postb2",
                   "eigen_R", "Vtz", "z_null_norm2",
                   "residuals", "fitted_without_l", "residual_variance")

  for (field in rss_fields) {
    if (field %in% names(model)) {
      model[[field]] <- NULL
    }
  }

  return(model)
}
