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
get_var_y.ss <- function(data, ...) {
  return(data$yty / (data$n - 1))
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
initialize_susie_model.ss <- function(data, params, var_y, ...) {

  # Base model
  model <- initialize_matrices(data, params, var_y)

  # Append predictor weights and initialize non-sparse quantities
  if (params$unmappable_effects == "inf") {
    model <- refresh_inf_omega(data, model, var_y, tau2 = 0)
    model$tau2  <- 0
    model$theta <- rep(0, data$p)
  } else if (params$unmappable_effects == "ash") {
    pm <- if (!is.null(data$XtX)) data$XtX else data$X
    model$predictor_weights <- attr(pm, "d")
    model <- init_ash_fields(model, data$n, data$p, params$L, is_individual = FALSE)
  } else if (params$unmappable_effects == "ash_filter_archived") {
    pm <- if (!is.null(data$XtX)) data$XtX else data$X
    model$predictor_weights <- attr(pm, "d")
    model <- init_ash_fields_filter_archived(model, data$n, data$p, params$L, is_individual = FALSE)
  } else {
    pm <- if (!is.null(data$XtX)) data$XtX else data$X
    model$predictor_weights <- attr(pm, "d")

    # Initialize NIG parameters
    if (params$use_NIG) {
      model$rv <- rep(1, params$L)
      model$marginal_loglik <- rep(as.numeric(NA), params$L)
    }
  }

  return(model)
}

# Initialize fitted values
#' @keywords internal
initialize_fitted.ss <- function(data, mat_init) {
  return(list(XtXr = compute_Rv(data, colSums(mat_init$alpha * mat_init$mu))))
}

# Validate Prior Variance
#' @keywords internal
validate_prior.ss <- function(data, params, model, ...) {
  if (isTRUE(params$check_prior)) {
    if (is.null(data$zm)) {
      bhat <- data$Xty / model$predictor_weights
      shat <- sqrt(model$sigma2 / model$predictor_weights)
      z <- bhat / shat
      data$zm <- max(abs(z[!is.nan(z)]))
    }
    if (any(model$V > 100 * (data$zm^2))) {
      stop(errorCondition(paste0(
        "Estimated prior variance is unreasonably large.\n",
        "This is usually caused by mismatch between the summary statistics and the R matrix.\n",
        "Please check the input."), class = "susie_prior_error"))
    }
  }
  return(validate_prior.default(data, params, model, ...))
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
compute_residuals.ss <- function(data, params, model, l, ...) {
  if (params$unmappable_effects == "inf")
    return(inf_residuals(data, model, l))

  sw_l <- get_slot_weight(model, l)
  inflate <- !is.null(get_current_R_finite_B(data, model))
  if (params$use_NIG || inflate)
    b_minus_l <- get_sparse_effect(model, exclude = l)

  # Remove lth effect from fitted values (scaled by slot weight)
  XtXr_without_l <- model$XtXr - sw_l * effect_product(data, model, l)

  # Compute residuals (ash subtracts unmappable effect X'X*theta).
  is_ash <- params$unmappable_effects %in% c("ash", "ash_filter_archived")
  if (is_ash) {
    model$residuals <- data$Xty - model$XtX_theta - XtXr_without_l
  } else {
    model$residuals <- data$Xty - XtXr_without_l
  }

  model$fitted_without_l  <- XtXr_without_l
  model$residual_variance <- model$sigma2

  # NIG prior: compute residual sum of squares
  if (params$use_NIG) {
    model$yy_residual <- as.numeric(
      data$yty - 2 * sum(b_minus_l * data$Xty) + sum(b_minus_l * XtXr_without_l))
    model$yy_residual <- max(model$yy_residual, .Machine$double.eps)
  }

  if (!inflate) return(apply_inflation_state(model, NULL))

  # Inflation uses the same effect as the residual, including theta for ASH.
  if (is_ash && !is.null(model$theta)) {
    XtX_theta <- if (!is.null(model$XtX_theta))
                   model$XtX_theta
                 else compute_Rv(data, model$theta)
    b_for_infl    <- b_minus_l + model$theta
    XtXr_for_infl <- XtXr_without_l + XtX_theta
  } else {
    b_for_infl    <- b_minus_l
    XtXr_for_infl <- XtXr_without_l
  }
  infl_state <- compute_shat2_inflation(data, model, XtXr_for_infl,
                                        b_for_infl, model$residuals)
  model <- apply_inflation_state(model, infl_state)

  return(model)
}

# Posterior expected log-likelihood for a single effect regression
#' @keywords internal
SER_posterior_e_loglik.ss <- function(data, params, model, l) {
  if (params$unmappable_effects == "inf" && is.null(model$shat2_inflation)) {
    Eb  <- model$alpha[l, ] * model$mu[l, ]
    Eb2 <- model$alpha[l, ] * model$mu2[l, ]
    # SuSiE-inf: Omega-weighted likelihood
    return(-0.5 * (-2 * sum(Eb * model$residuals) + sum(model$predictor_weights * as.vector(Eb2))))
  } else {
    shat2 <- model$residual_variance / model$predictor_weights
    if (!is.null(model$shat2_inflation))
      shat2 <- shat2 * model$shat2_inflation
    return(gaussian_ser_posterior_e_loglik(
      model$alpha[l, ], model$mu[l, ], model$mu2[l, ],
      model$residuals / model$predictor_weights, shat2))
  }
}

# Calculate KL divergence
#' @keywords internal
compute_kl.ss <- function(data, params, model, l) {
  if (params$use_NIG) {
    model$KL[l] <- NA_real_
  } else {
    model <- compute_kl.default(data, params, model, l)
  }
  return(model)
}

# Expected Squared Residuals
#' @keywords internal
get_ER2.ss <- function(data, model) {
  if (!is.null(data[["er2"]])) return(data$er2)
  B       <- model$alpha * model$mu
  postb2  <- model$alpha * model$mu2 # Posterior second moment.
  # Slot-weight correction: E[||y - sum_l c_l X beta^(l)||^2] under Bern(chat_l)
  # = y'y - 2 betabar_w' X'y + betabar_w' X'X betabar_w
  #   + sum_l chat_l * E[b^(l)' X'X b^(l)] - chat_l^2 * bbar_l' X'X bbar_l
  # When slot_weights is NULL (all weights = 1), reduces to the standard formula.
  sw <- get_slot_weights(model)
  betabar <- colSums(sw * B)                                      # c_hat-weighted mean
  per_slot_XB2 <- rowSums(compute_BR(data, B) * B)                # bbar_l' R bbar_l
  per_slot_Eb2 <- as.vector(postb2 %*% model$predictor_weights)   # diag(X'X)' (alpha*mu2)_l

  return(data$yty - 2 * sum(betabar * data$Xty) + sum(betabar * compute_Rv(data, betabar)) -
           sum(sw^2 * per_slot_XB2) + sum(sw * per_slot_Eb2) +
           2 * sum(model$pair$cross))
}

# Expected log-likelihood for the sufficient-stats path.  Without inflation,
# the standard regression log-likelihood under sigma2 (matches Eloglik.individual).
# With finite-R inflation, the SER posterior fits a betahat-scale augmented
# model; switch to the matching data-fit term.  Affects ELBO only; PIP/CS/
# sigma2 (which goes through est_residual_variance, not Eloglik) are unchanged.
#' @keywords internal
Eloglik.ss <- function(data, model) {
  if (!is.null(model$shat2_inflation))
    return(compute_augmented_eloglik_ss(data, model))
  -data$n / 2 * log(2 * pi * model$sigma2) -
    1 / (2 * model$sigma2) * get_ER2(data, model)
}

# Variational expectation of the augmented betahat-scale Gaussian log-
# likelihood under finite-R inflation.  Form derived in
# ld_mismatch_generativemodel.tex Sec. "Variational ELBO under the
# augmented variance".  The Var_q[(X'X beta)_j] correction requires
# (X'X)^2 element-wise; formed on each call.
#' @keywords internal
compute_augmented_eloglik_ss <- function(data, model) {
  pw     <- model$predictor_weights
  infl   <- model$shat2_inflation
  sigma2 <- model$sigma2
  p      <- length(pw)

  sw  <- get_slot_weights(model)
  am  <- model$alpha * model$mu
  am2 <- model$alpha * model$mu2
  betabar  <- colSums(sw * am)

  res_mean <- data$Xty - compute_Rv(data, betabar)

  XtX <- if (!is.null(data$XtX)) data$XtX else crossprod(data$X)
  XtX_sq <- XtX * XtX
  F_mat <- am  %*% XtX
  G_mat <- am2 %*% XtX_sq
  var_corr <- as.vector(crossprod(G_mat - F_mat^2, sw^2))

  -p / 2 * log(2 * pi) -
    0.5 * sum(log(sigma2 * infl / pw)) -
    0.5 * sum((res_mean^2 + var_corr) / (pw * sigma2 * infl))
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
update_fitted_values.ss <- function(data, params, model, l, ...) {
  if (params$unmappable_effects == "inf") {
    model$XtXr <- compute_Rv(data, get_total_effect(model))
  } else {
    sw_l <- get_slot_weight(model, l)
    model <- cache_effect_product(data, model, l)
    model$XtXr <- model$fitted_without_l + sw_l * effect_product(data, model, l)
  }
  return(model)
}

# Update derived quantities for ss data
#' @keywords internal
update_derived_quantities.ss <- function(data, params, model) {
  if (params$unmappable_effects == "inf") {
    model <- refresh_inf_omega(data, model)
    # Update fitted values to include theta
    model$XtXr <- compute_Rv(data, get_total_effect(model))
    return(model)
  } else {
    return(update_derived_quantities.default(data, params, model))
  }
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
get_scale_factors.ss <- function(data, params) {
  pm <- if (!is.null(data$XtX)) data$XtX else data$X
  return(attr(pm, "scaled:scale"))
}

# Get intercept
#' @keywords internal
get_intercept.ss <- function(data, params, model, ...) {
  return(data$y_mean - sum(data$X_colmeans * (get_total_effect(model) / model$X_column_scale_factors)))
}

# Get Fitted Values
#' @keywords internal
get_fitted.ss <- function(data, params, model, ...) {
  return(get_fitted.default(data, params, model, ...))
}

# Get Credible Sets
#' @keywords internal
get_cs.ss <- function(data, params, model, ...) {
  if (is.null(params$coverage) ||
      (is.null(params$min_abs_corr) && is.null(params$median_abs_corr))) {
    return(NULL)
  }

  if (!is.null(data$X)) {
    # Low-rank X path: data$X is B x p, columns are variables
    return(susie_get_cs(model,
                        X               = data$X,
                        coverage        = params$coverage,
                        min_abs_corr    = params$min_abs_corr, median_abs_corr = params$median_abs_corr,
                        n_purity        = params$n_purity,
                        cs_extension_corr = params$cs_extension_corr))
  }

  if (any(!(diag(data$XtX) %in% c(0, 1)))) {
    Xcorr <- structure(list(XtX = data$XtX), class = "scaled_XtX")
  } else {
    Xcorr <- data$XtX
  }

  return(susie_get_cs(model,
                      Xcorr           = Xcorr,
                      check_symmetric = FALSE,
                      coverage        = params$coverage,
                      min_abs_corr    = params$min_abs_corr, median_abs_corr = params$median_abs_corr,
                      n_purity        = params$n_purity,
                      cs_extension_corr = params$cs_extension_corr))
}

# Lazy submatrix extraction for scaled_XtX objects.
# Computes the correlation submatrix for the requested indices by delegating
# to safe_cov2cor (which is now BLAS-free). This avoids materializing the
# full n x n correlation matrix in get_cs.ss.
#' @keywords internal
`[.scaled_XtX` <- function(x, i, j, drop = TRUE) {
  sub <- safe_cov2cor(x$XtX[i, j, drop = FALSE])
  if (drop && (nrow(sub) == 1L || ncol(sub) == 1L))
    sub <- drop(sub)
  sub
}

# Get Variable Names
#' @keywords internal
get_variable_names.ss <- function(data, model, ...) {
  pm <- if (!is.null(data$XtX)) data$XtX else data$X
  return(assign_names(data, model, colnames(pm)))
}

# Get univariate z-score
#' @keywords internal
get_zscore.ss <- function(data, params, model, ...) {
  return(get_zscore.default(data, params, model))
}

# Clean up model object for sufficient statistics data
#' @keywords internal
cleanup_model.ss <- function(data, params, model, ...) {
  # Remove common fields
  model <- cleanup_model.default(data, params, model, ...)

  # FIXME: for non-standard fields please connect them to "runtime_xx" where xx is unmappable effect option
  
  # Remove SS-specific fields for unmappable effects
  if (!is.null(params$unmappable_effects) && params$unmappable_effects == "inf") {
    unmappable_fields <- c("omega_var", "XtOmegay")
    
    for (field in unmappable_fields) {
      if (field %in% names(model)) {
        model[[field]] <- NULL
      }
    }
  } else if (!is.null(params$unmappable_effects) && params$unmappable_effects == "ash") {
    model <- cleanup_ash_fields(model)
  } else if (!is.null(params$unmappable_effects) && params$unmappable_effects == "ash_filter_archived") {
    model <- cleanup_ash_fields_filter_archived(model)
  }
  
  # Remove NIG specific temporary fields
  if (params$use_NIG) {
    model$marginal_loglik <- NULL
  }
  
  return(model)
}
