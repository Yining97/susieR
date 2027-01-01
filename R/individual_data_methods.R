# =============================================================================
# DATA INITIALIZATION & CONFIGURATION
#
# Functions for data object setup, configuration, and preprocessing.
# These prepare data objects for model fitting and handle data-specific
# configurations like unmappable effects.
#
# Functions: configure_data, get_var_y
# =============================================================================

# Get variance of y
#' @keywords internal
#' @importFrom stats var
get_var_y.individual <- function(data, ...) {
  return(var(drop(data$y)))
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
initialize_susie_model.individual <- function(data, params, var_y, ...) {

  # Base model
  model <- initialize_matrices(data, params, var_y)

  # SuSiE-inf: predictor_weights are the diag of X'OmegaX (eigenspace),
  # not attr(X, "d").  Also cache omega_var and XtOmegay for the first
  # SER pass.
  if (params$unmappable_effects == "inf") {
    model <- refresh_inf_omega(data, model, var_y, tau2 = 0)
    model$tau2  <- 0
    model$theta <- rep(0, data$p)
    return(model)
  }

  # Append predictor weights
  model$predictor_weights <- attr(data$X, "d")

  # Initialize NIG parameters
  if (params$use_NIG) {
    model$rv <- rep(1, params$L)
    model$marginal_loglik <- rep(as.numeric(NA), params$L)
  }

  # Initialize ash (Mr.ASH) tracking fields
  if (params$unmappable_effects == "ash") {
    model <- init_ash_fields(model, data$n, data$p, params$L, is_individual = TRUE)
  } else if (params$unmappable_effects == "ash_filter_archived") {
    model <- init_ash_fields_filter_archived(model, data$n, data$p, params$L, is_individual = TRUE)
  }

  return(model)
}

# Initialize fitted values
#' @keywords internal
initialize_fitted.individual <- function(data, mat_init) {
  return(list(Xr = compute_Xb(data$X, colSums(mat_init$alpha * mat_init$mu))))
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

# A null effect can leave the same residual for the next SER or TER.
residual_crossprod <- function(data, model, r) {
  if (identical(class(data), "individual") &&
      identical(r, model$raw_residuals, num.eq = FALSE)) model$residuals
  else compute_Xty(data$X, r)
}

# Compute residuals for single effect regression
#' @keywords internal
compute_residuals.individual <- function(data, params, model, l, ...) {
  if (params$unmappable_effects == "inf")
    return(inf_residuals(data, model, l))

  # Remove lth effect from fitted values (scaled by slot weight)
  sw_l <- get_slot_weight(model, l)
  Xr_without_l <- model$Xr - sw_l * effect_product(data, model, l)

  # Compute residuals
  if (params$unmappable_effects %in% c("ash", "ash_filter_archived")) {
    # Subtract both sparse effects (without l) and ash theta
    R <- data$y - Xr_without_l - model$X_theta
  } else {
    R <- data$y - Xr_without_l
  }

  # Store unified residuals in model
  model$residuals         <- residual_crossprod(data, model, R)
  model$fitted_without_l  <- Xr_without_l
  model$raw_residuals     <- R
  model$residual_variance <- model$sigma2  # Standard residual variance

  return(model)
}

# Posterior expected log-likelihood for single effect regression
#' @keywords internal
SER_posterior_e_loglik.individual <- function(data, params, model, l) {
  Eb  <- model$alpha[l, ] * model$mu[l, ]
  Eb2 <- model$alpha[l, ] * model$mu2[l, ]

  if (params$unmappable_effects == "inf") {
    # SuSiE-inf: Omega-weighted likelihood (matches SER_posterior_e_loglik.ss).
    # raw_residuals is not maintained on the inf path; the marginal y-density
    # constant is absorbed by the standard compute_kl.default rather than
    # being canceled here.
    return(-0.5 * (-2 * sum(Eb * model$residuals) +
                     sum(model$predictor_weights * as.vector(Eb2))))
  }

  return(-0.5 * data$n * log(2 * pi * model$sigma2) -
           0.5 / model$sigma2 * (sum(model$raw_residuals * model$raw_residuals)
                                 - 2 * sum(model$raw_residuals * effect_product(data, model, l, Eb)) +
                                   sum(model$predictor_weights * Eb2)))
}

# Calculate KL divergence
#' @keywords internal
compute_kl.individual <- function(data, params, model, l) {
  if (params$unmappable_effects == "inf") {
    # SuSiE-inf: standard form KL = -lbf + SER_posterior_e_loglik (no
    # marginal-y constant to cancel since SER_posterior on the inf path
    # already omits it).
    return(compute_kl.default(data, params, model, l))
  }

  if (params$use_NIG) {
    kl <- NA_real_
  } else {
    model <- cache_effect_product(data, model, l)
    loglik_term <- model$lbf[l] + sum(dnorm(model$raw_residuals, 0, sqrt(model$sigma2), log = TRUE))
    kl <- -loglik_term + SER_posterior_e_loglik(data, params, model, l)
  }

  # Store in model and return
  model$KL[l] <- kl
  return(model)
}

# Expected squared residuals
#' @keywords internal
get_ER2.individual <- function(data, model) {
  if (!is.null(data[["er2"]])) return(data$er2)
  Xr_L <- compute_MXt(model$alpha * model$mu, data$X)
  postb2 <- model$alpha * model$mu2
  # For ash, subtract theta contribution from residuals
  y_adj <- if (!is.null(model$X_theta)) data$y - model$X_theta else data$y
  # Slot-weight correction: E[||y - sum_l c_l X beta^(l)||^2] under Bern(chat_l)
  # = ||y - Xr||^2 + sum_l chat_l * E[||X b^(l)||^2] - chat_l^2 * ||X bbar_l||^2
  # When slot_weights is NULL (all weights = 1), reduces to the standard formula.
  sw <- get_slot_weights(model)
  per_slot_Eb2 <- as.vector(postb2 %*% model$predictor_weights)  # L-vector
  per_slot_Xb2 <- rowSums(Xr_L^2)                                # L-vector
  return(sum((y_adj - model$Xr)^2) + sum(sw * per_slot_Eb2 - sw^2 * per_slot_Xb2) +
           2 * sum(model$pair$cross))
}

# Expected log-likelihood
#' @keywords internal
Eloglik.individual <- function(data, model) {
  return(-data$n / 2 * log(2 * pi * model$sigma2) -
           1 / (2 * model$sigma2) * get_ER2(data, model))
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
update_fitted_values.individual <- function(data, params, model, l, ...) {
  if (params$unmappable_effects == "inf") {
    model$Xr <- as.vector(compute_Xb(data$X, get_total_effect(model)))
    return(model)
  }

  # NIG-EM can change the posterior after the KL step.
  if (isTRUE(params$use_NIG)) model <- cache_effect_product(data, model, l)
  sw_l <- get_slot_weight(model, l)
  model$Xr <- model$fitted_without_l + sw_l * effect_product(data, model, l)

  return(model)
}

# Update derived quantities for individual data
#' @keywords internal
update_derived_quantities.individual <- function(data, params, model) {
  if (params$unmappable_effects == "inf") {
    model <- refresh_inf_omega(data, model)
    model$Xr <- as.vector(compute_Xb(data$X, get_total_effect(model)))
    return(model)
  }
  if (params$unmappable_effects %in% c("ash", "ash_filter_archived")) {
    # ASH tracks theta separately in X_theta.
    model$Xr <- as.vector(compute_Xb(data$X, get_sparse_effect(model)))
    return(model)
  }
  return(update_derived_quantities.default(data, params, model))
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

# Get column scale factors
#' @keywords internal
get_scale_factors.individual <- function(data, params) {
  return(attr(data$X, "scaled:scale"))
}

# Get intercept
#' @keywords internal
get_intercept.individual <- function(data, params, model, ...) {
  if (params$intercept) {
    return(data$mean_y - sum(attr(data$X, "scaled:center") *
                               (get_total_effect(model) / attr(data$X, "scaled:scale"))))
  } else {
    return(0)
  }
}

# Get Fitted Values
#' @keywords internal
get_fitted.individual <- function(data, params, model, ...) {
  if (params$intercept) {
    fitted <- model$Xr + data$mean_y
  } else {
    fitted <- model$Xr
  }

  # Include ash theta contribution
  if (!is.null(model$X_theta)) {
    fitted <- fitted + model$X_theta
  }

  fitted <- drop(fitted)
  names(fitted) <- `if`(is.null(names(data$y)), rownames(data$X), names(data$y))

  return(fitted)
}

# Get Credible Sets
#' @keywords internal
get_cs.individual <- function(data, params, model, ...) {
  if (is.null(params$coverage) || is.null(params$min_abs_corr)) {
    return(NULL)
  }

  return(susie_get_cs(model,
                      X            = data$X,
                      coverage     = params$coverage,
                      min_abs_corr = params$min_abs_corr, median_abs_corr = params$median_abs_corr,
                      n_purity     = params$n_purity,
                      cs_extension_corr = params$cs_extension_corr))
}


# Get Variable Names
#' @keywords internal
get_variable_names.individual <- function(data, model, ...) {
  return(assign_names(data, model, colnames(data$X)))
}

# Get univariate z-score
#' @keywords internal
get_zscore.individual <- function(data, params, model, ...) {
  if (isFALSE(params$compute_univariate_zscore)) {
    return(get_zscore.default(data, params, model))
  }

  X <- data$X

  if (!is.matrix(X)) {
    warning_message(
      "Calculation of univariate regression z-scores is not ",
      "implemented specifically for sparse or trend filtering ",
      "matrices, so this step may be slow if the matrix is large; ",
      "to skip this step set compute_univariate_zscore = FALSE.",
      style = "hint"
    )
  }
  if (!is.null(model$null_weight) && model$null_weight != 0) {
    X <- X[, 1:(ncol(X) - 1)]
  }

  return(calc_z(X, data$y, center = params$intercept, scale = params$standardize))
}

# Clean up model object for individual data
#' @keywords internal
cleanup_model.individual <- function(data, params, model, ...) {
  # Remove common fields
  model <- cleanup_model.default(data, params, model, ...)

  # Remove individual-specific temporary fields
  model$raw_residuals <- NULL

  # Remove NIG specific temporary fields
  if (params$use_NIG) {
    model$marginal_loglik <- NULL
  }

  # Remove ash-specific runtime fields
  if (!is.null(params$unmappable_effects) && params$unmappable_effects == "ash") {
    model <- cleanup_ash_fields(model)
  } else if (!is.null(params$unmappable_effects) && params$unmappable_effects == "ash_filter_archived") {
    model <- cleanup_ash_fields_filter_archived(model)
  }

  return(model)
}
