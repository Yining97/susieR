# =============================================================================
# SINGLE EFFECT REGRESSION
#
# Performs single effect regression for the lth effect in the SuSiE model.
# Computes posterior moments, log Bayes factors, and optimizes prior variance.
# =============================================================================
#'
#' @param data Data object (individual, ss, or rss_lambda)
#' @param params Validated params object
#' @param model Current SuSiE model object
#' @param l Effect index being updated
#'
#' @return Updated model with alpha, mu, mu2, lbf, lbf_variable, V, and KL stored for the lth effect
#'
#' @keywords internal
#' @noRd
single_effect_regression <- function(data, params, model, l) {
    if (!params$estimate_prior_method %in%
        c("optim", "uniroot", "simple", "none", "EM", "fixed_mixture")) {
      stop("Invalid option for estimate_prior_method: ",
           params$estimate_prior_method)
    }

    # Fixed mixture prior path: evaluate BFs on a pre-specified variance grid
    # with given mixture weights, bypassing scalar V optimization entirely.
    # Activated by estimate_prior_method = "fixed_mixture" with non-NULL
    # prior_variance_grid and mixture_weights in params.
    if (params$estimate_prior_method == "fixed_mixture") {
      ser_stats <- compute_ser_statistics(data, params, model, l)
      model <- loglik_mixture(data, params, model, ser_stats, l)
      model <- calculate_posterior_moments_mixture(data, params, model, l)
      model <- compute_kl(data, params, model, l)
      # Store effective V as posterior-weighted grid mean (for diagnostics)
      V_eff <- sum(params$mixture_weights * params$prior_variance_grid)
      model <- set_prior_variance_l(model, l, V_eff)
      return(model)
    }

    # Two S3 hook slots: pre/post loglik. Defaults dispatch on
    # `params$estimate_prior_method`; downstream classes override.

    V <- get_prior_variance_l(model, l)
    ser_stats <- compute_ser_statistics(data, params, model, l)

    out <- pre_loglik_prior_hook(data, params, model, ser_stats,
                                 l = l, V_init = V)
    V     <- out$V
    model <- out$model

    posterior <- function(model, V) {
      model <- loglik(data, params, model, V, ser_stats, l)
      if (fixed_design(data))
        calculate_posterior_moments(data, params, model, V, l, ser_stats = ser_stats)
      else calculate_posterior_moments(data, params, model, V, l)
    }
    model <- posterior(model, V)
    model <- compute_kl(data, params, model, l)

    out <- post_loglik_prior_hook(data, params, model, ser_stats,
                                  l = l, V_init = V)
    V     <- out$V
    model <- out$model

    model <- set_prior_variance_l(model, l, V)
    if (isTRUE(params$use_NIG) && params$estimate_prior_method == "EM") {
      # EM changes V after the E-step; return the posterior at the new V.
      model <- posterior(model, V)
    }
    model
  }

# Mixtures can change the design between sweeps. Leave subclasses to dispatch.
fixed_design <- function(data) {
  length(class(data)) == 1L && class(data) %in% c("individual", "ss", "rss_lambda")
}

# Save the unweighted product for KL, fitted values and the next sweep.
cache_effect_product <- function(data, model, l) {
  if (is.null(model$runtime) || !fixed_design(data)) return(model)
  b <- model$alpha[l, ] * model$mu[l, ]
  model$runtime$products[[l]] <- list(b = b, value = effect_product(data, model, l, b))
  model
}

effect_product <- function(data, model, l, b = model$alpha[l, ] * model$mu[l, ]) {
  products <- model$runtime$products
  if (l <= length(products) && identical(products[[l]]$b, b, num.eq = FALSE))
    return(products[[l]]$value)
  if (!is.null(model$runtime$zero) && isTRUE(all(b == 0)))
    return(model$runtime$zero)
  if (inherits(data, "individual")) compute_Xb(data$X, b) else compute_Rv(data, b)
}

# Individual data and sufficient statistics share the SER after residualization.
compute_ser_statistics.ss <- function(data, params, model, l, ...) {
  if (isTRUE(params$use_NIG) && fixed_design(data))
    return(nig_model_stats(params, model))

  betahat <- (1 / model$predictor_weights) * model$residuals
  shat2   <- model$residual_variance / model$predictor_weights

  # Inflate shat2 for finite-reference R variance tracking (tau_j^2 / sigma^2)
  if (!is.null(model$shat2_inflation))
    shat2 <- shat2 * model$shat2_inflation

  if (params$unmappable_effects == "inf") {
    return(list(betahat = betahat, shat2 = shat2, optim_init = model$V[l],
                optim_bounds = c(0, 1), optim_scale = "linear"))
  }
  list(betahat = betahat, shat2 = shat2,
       optim_init = log(max(c(betahat^2 - shat2, 1), na.rm = TRUE)),
       optim_bounds = c(-30, 15), optim_scale = "log")
}
compute_ser_statistics.individual <- compute_ser_statistics.ss

calculate_posterior_moments.ss <- function(data, params, model, V, l, ...,
                                          ser_stats = nig_model_stats(params, model)) {
  if (params$use_NIG) {
    moments <- nig_moments(nig_posterior_parameters(ser_stats, V))
    model$rv[l] <- sum(model$alpha[l, ] * moments$rv)
    model$nig$shape[l] <- moments$shape
    model$nig$rate[l, ] <- moments$rate
    model$nig$scale2[l, ] <- moments$scale2
  } else {
    # Standard Gaussian posterior calculations
    shat2 <- model$residual_variance / model$predictor_weights
    if (!is.null(model$shat2_inflation))
      shat2 <- shat2 * model$shat2_inflation

    betahat <- model$residuals / model$predictor_weights
    moments <- gaussian_ser_moments(betahat, shat2, V)
  }

  # Store posterior moments in model
  store_ser_moments(model, l, moments)
}
calculate_posterior_moments.individual <- calculate_posterior_moments.ss

#' @importFrom Matrix colSums
#' @importFrom stats dnorm cor
#' @keywords internal
ser_loglik <- function(data, params, model, V, ser_stats, l = NULL, ...) {
  if (params$use_NIG) {
    if (is.null(ser_stats$explained)) ser_stats <- nig_model_stats(params, model)
    lbf <- nig_ser_evaluator(ser_stats)(V)
  } else {
    # Standard Gaussian prior log Bayes factors
    lbf <- gaussian_ser_lbf(ser_stats$betahat, ser_stats$shat2, V)
  }

  ser_res <- apply_ser_lbf(model, lbf, ser_stats$shat2, l,
                           exact_prior = params$use_NIG)

  if (is.null(l)) return(ser_res$lbf_model)
  model <- ser_res$model
  if (params$use_NIG) {
    model$marginal_loglik[l] <- compute_marginal_loglik(
      ser_res$lbf_model, params$n_effective, ser_stats$yy,
      params$alpha0, params$beta0, TRUE)
  } else if (inherits(data, "ss")) {
    model <- record_R_bf_attenuation(model, ser_stats, lbf, V, l)
  }
  model
}
loglik.ss <- loglik.individual <- ser_loglik

#' @importFrom matrixStats logSumExp
#' @keywords internal
neg_loglik.ss <- function(data, params, model, V_param, ser_stats, ...) {
  # Convert parameter to V based on optimization scale.  SuSiE-inf optimizes
  # on the linear scale; the rest use the log scale.
  V <- if (ser_stats$optim_scale == "log") exp(V_param) else V_param

  if (params$unmappable_effects == "inf") {
    pw   <- model$predictor_weights
    infl <- if (!is.null(model$shat2_inflation)) model$shat2_inflation else 1
    return(-logSumExp(
      -0.5 * log(1 + V * pw / infl) +
        V * model$residuals^2 / (2 * infl * (1 + V * pw / infl)) +
        log(model$pi + sqrt(.Machine$double.eps))
    ))
  }

  -ser_loglik(data, params, model, V, ser_stats)
}
neg_loglik.individual <- neg_loglik.ss

#' Gaussian single-effect log Bayes factors
#'
#' Plain helper, not S3: once a backend has reduced its residual problem to
#' `betahat`, `shat2`, and scalar prior variance `V`, the Gaussian ABF is common.
#' The Wakefield form is algebraically equivalent to the normal-density ratio
#' for positive `shat2`, and avoids Inf - Inf in degenerate null-weight columns.
#'
#' @keywords internal
#' @noRd
gaussian_ser_lbf <- function(betahat, shat2, V) {
  gaussian_ser_evaluator(betahat, shat2)(V)
}

# Brent varies only V. With prior weights, return the scalar objective.
gaussian_ser_evaluator <- function(betahat, shat2, prior_weights = NULL) {
  h <- 0.5 * betahat^2
  s <- pmax(shat2, .Machine$double.eps)
  missing <- !is.finite(betahat) | !is.finite(shat2)
  if (!is.null(prior_weights)) {
    log_pi <- log(prior_weights + sqrt(.Machine$double.eps))
    if (isTRUE(all(s == s[1L]))) s <- s[1L]
  }
  function(V) {
    lbf <- -0.5 * log(1 + V / s) + h * V / (s * (V + s))
    lbf[missing] <- 0
    if (is.null(prior_weights)) return(lbf)
    compute_posterior_weights(lbf + log_pi, log_only = TRUE)
  }
}

#' Apply single-effect log Bayes factors to a model
#'
#' Shared writeback for scalar-prior SER methods. If `l` is NULL, returns only
#' the model-level log Bayes factor for prior-variance optimization.
#'
#' @keywords internal
#' @noRd
apply_ser_lbf <- function(model, lbf, shat2, l = NULL, exact_prior = FALSE) {
  stable_res <- if (exact_prior)
    list(lbf = lbf, lpo = lbf + log(model$pi))
  else
    lbf_stabilization(lbf, model$pi, shat2)
  weights_res <- compute_posterior_weights(stable_res$lpo)

  if (is.null(l))
    return(list(model = model, lbf_model = weights_res$lbf_model,
                weights = weights_res, stable = stable_res))

  model$alpha[l, ]        <- weights_res$alpha
  model$lbf[l]            <- weights_res$lbf_model
  model$lbf_variable[l, ] <- stable_res$lbf
  list(model = model, lbf_model = weights_res$lbf_model,
       weights = weights_res, stable = stable_res)
}

#' Gaussian posterior moments for one SER
#'
#' Plain helper for the common conjugate normal update.
#'
#' @keywords internal
#' @noRd
gaussian_ser_moments <- function(betahat, shat2, V) {
  post_var  <- V * shat2 / (V + shat2)
  post_mean <- post_var / shat2 * betahat
  no_info <- !is.finite(betahat) | !is.finite(shat2)
  post_var[no_info] <- 0
  post_mean[no_info] <- 0
  list(post_mean = post_mean, post_mean2 = post_var + post_mean^2)
}

#' Gaussian posterior expected log-likelihood for one SER
#' @keywords internal
#' @noRd
gaussian_ser_posterior_e_loglik <- function(alpha, mu, mu2,
                                            betahat, shat2) {
  finite_info <- is.finite(shat2)
  Eb  <- alpha * mu
  Eb2 <- alpha * mu2
  -0.5 * sum((-2 * Eb[finite_info] * betahat[finite_info] +
                Eb2[finite_info]) / shat2[finite_info])
}

#' Store SER posterior moments for effect l
#' @keywords internal
#' @noRd
store_ser_moments <- function(model, l, moments) {
  model$mu[l, ]  <- moments$post_mean
  model$mu2[l, ] <- moments$post_mean2
  model
}

#' Pre-loglik prior-update hook
#'
#' S3 generic, called between SER stats and `loglik`. Default
#' routes to `optimize_prior_variance` for `optim` / `uniroot` /
#' `simple`. Returns `list(V, model)`.
#'
#' @export
#' @keywords internal
pre_loglik_prior_hook <- function(data, params, model, ser_stats,
                                  l, V_init) {
  UseMethod("pre_loglik_prior_hook")
}

#' @export
#' @keywords internal
pre_loglik_prior_hook.default <- function(data, params, model, ser_stats,
                                          l, V_init) {
  if (params$estimate_prior_method %in% c("optim", "uniroot", "simple")) {
    return(optimize_prior_variance(data, params, model, ser_stats,
                                   l = l, V_init = V_init))
  }
  list(V = V_init, model = model)
}

#' Post-loglik prior-update hook
#'
#' S3 generic, called after `loglik` / posterior moments / KL.
#' Default routes to `optimize_prior_variance` for `EM`. Returns
#' `list(V, model)`.
#'
#' @export
#' @keywords internal
post_loglik_prior_hook <- function(data, params, model, ser_stats,
                                   l, V_init) {
  UseMethod("post_loglik_prior_hook")
}

#' @export
#' @keywords internal
post_loglik_prior_hook.default <- function(data, params, model, ser_stats,
                                           l, V_init) {
  if (identical(params$estimate_prior_method, "EM")) {
    return(optimize_prior_variance(
      data, params, model, ser_stats,
      l       = l,
      alpha   = get_alpha_l(model, l),
      moments = get_posterior_moments_l(model, l),
      V_init  = V_init))
  }
  list(V = V_init, model = model)
}

# =============================================================================
# PRIOR VARIANCE OPTIMIZATION
#
# Optimizes prior variance for single effects using different methods.
# Handles optim, EM, simple methods and null threshold checking.
# =============================================================================

#' Per-effect prior variance update (S3 generic)
#'
#' Dispatched on the data class so downstream packages with non-scalar
#' prior structures (e.g., mfsusieR's adaptive mixture-of-normals
#' prior, future cross-modality priors) can run a per-effect prior
#' update step here while reusing the surrounding SER scaffolding.
#'
#' The default path implements the standard susieR scalar-V
#' optimization (`optim` Brent / `uniroot` / `EM` / `simple` /
#' `none`) plus the post-optimization null-threshold check.
#'
#' @param data Data object (e.g., `individual`, `ss`, `rss_lambda`,
#'   or a downstream class such as `mv_individual`, `mf_individual`).
#' @param params Validated params object.
#' @param model Current SuSiE model object.
#' @param ser_stats SER statistics and optimization parameters from
#'   `compute_ser_statistics`.
#' @param l Index of the effect being updated. Used by downstream
#'   methods that need per-effect state (e.g., the EM mixture-weight
#'   path); the default method uses it only for diagnostic purposes.
#' @param alpha Per-SNP posterior weights for effect `l`, supplied by
#'   the EM path (`get_alpha_l(model, l)`); `NULL` on the pre-loglik
#'   call.
#' @param moments Posterior moments for effect `l`, supplied by the
#'   EM path (`get_posterior_moments_l(model, l)`); `NULL` on the
#'   pre-loglik call.
#' @param V_init Initial value for the prior variance scalar.
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{`V`}{numeric scalar, the optimized prior variance for
#'     effect `l`.}
#'   \item{`model`}{the (possibly mutated) model object. The default
#'     method leaves `model` unchanged; downstream methods may write
#'     prior-state updates here (e.g., mixture-weight vectors).}
#' }
#'
#' @keywords internal
#' @noRd
optimize_prior_variance <- function(data, params, model, ser_stats,
                                    l       = NULL,
                                    alpha   = NULL,
                                    moments = NULL,
                                    V_init  = NULL) {
  UseMethod("optimize_prior_variance")
}

#' Optimize a scalar SER prior variance
#'
#' Shared implementation for one-dimensional scalar-prior updates. Callers
#' supply likelihood closures on the backend's optimization scale.
#'
#' @keywords internal
#' @noRd
optimize_scalar_prior_variance <- function(V_init, estimate_prior_method,
                                           neg_loglik_fn, loglik_fn,
                                           optim_init, optim_bounds,
                                           optim_scale,
                                           check_null_threshold = 0) {
  V <- V_init
  if (estimate_prior_method == "optim") {
    V_param_opt <- optim(par = optim_init, fn = neg_loglik_fn,
                         method = "Brent",
                         lower = optim_bounds[1],
                         upper = optim_bounds[2])$par

    V_new <- if (optim_scale == "linear") V_param_opt else exp(V_param_opt)
    V_param_init <- if (optim_scale == "linear") V else log(V)
    if (neg_loglik_fn(V_param_opt) > neg_loglik_fn(V_param_init))
      V_new <- V
    V <- V_new
  } else if (estimate_prior_method == "uniroot") {
    neg_loglik_grad <- function(V_param) {
      h <- max(abs(V_param) * 1e-4, 1e-8)
      (neg_loglik_fn(V_param + h) - neg_loglik_fn(V_param - h)) / (2 * h)
    }

    V_root <- tryCatch(
      uniroot(neg_loglik_grad, interval = optim_bounds,
              extendInt = "yes",
              tol = .Machine$double.eps^0.25)$root,
      error = function(e) {
        if (optim_scale == "linear") V else log(V)
      }
    )

    V_new <- if (optim_scale == "linear") V_root else exp(V_root)
    V_param_init <- if (optim_scale == "linear") V else log(V)
    if (neg_loglik_fn(V_root) > neg_loglik_fn(V_param_init))
      V_new <- V
    V <- V_new
  } else if (!estimate_prior_method %in% c("simple", "none")) {
    stop("Invalid option for estimate_prior_method: ", estimate_prior_method)
  }

  if (estimate_prior_method != "none" &&
      loglik_fn(0) + check_null_threshold >= loglik_fn(V))
    V <- 0

  V
}

#' Default scalar-V prior-variance optimization
#'
#' Backbone implementation of `optimize_prior_variance`. Handles the
#' five `params$estimate_prior_method` cases (`optim`, `uniroot`,
#' `EM`, `simple`, `none`) on a scalar prior variance and runs the
#' post-optimization null-threshold check.
#'
#' @inheritParams optimize_prior_variance
#' @return A named list `list(V = ..., model = model)` (see
#'   `optimize_prior_variance` for the full contract). `model` is
#'   returned unchanged by this default method.
#' @keywords internal
#' @noRd
optimize_prior_variance.default <- function(data, params, model, ser_stats,
                                            l       = NULL,
                                            alpha   = NULL,
                                            moments = NULL,
                                            V_init  = NULL) {
  method <- params$estimate_prior_method
  nig <- isTRUE(params$use_NIG)
  fast <- method != "EM" && fixed_design(data) &&
    identical(ser_stats$optim_scale, "log") && (!nig || !is.null(ser_stats$explained))
  if (fast) {
    # Only consecutive, identical variance searches can share an optimum.
    key <- list(V_init, ser_stats, model$pi, method, params$check_null_threshold)
    last <- model$runtime$prior_opt
    if (identical(last$key, key, num.eq = FALSE))
      return(list(V = last$V, model = model))

    score <- if (nig) nig_ser_evaluator(ser_stats, model$pi)
    else gaussian_ser_evaluator(ser_stats$betahat, ser_stats$shat2, model$pi)
    neg <- function(t) -score(exp(t))
  } else {
    score <- function(V) loglik(data, params, model, V, ser_stats)
    neg <- function(t) neg_loglik(data, params, model, t, ser_stats)
  }

  if (nig && method == "optim") {
    V <- optimize_nig_variance(score, V_init, model$predictor_weights, model$pi)
  } else if (method == "EM") {
    V <- em_update_prior_variance(data, params, model, alpha, moments, V_init)
  } else {
    V <- optimize_scalar_prior_variance(
      V_init = V_init, estimate_prior_method = method,
      neg_loglik_fn = neg, loglik_fn = score,
      optim_init = ser_stats$optim_init,
      optim_bounds = ser_stats$optim_bounds,
      optim_scale = ser_stats$optim_scale,
      check_null_threshold = params$check_null_threshold)
  }

  if (nig && method != "none" && score(V) <= params$check_null_threshold)
    V <- 0
  if (fast && !is.null(model$runtime))
    model$runtime$prior_opt <- list(key = key, V = V)
  list(V = V, model = model)
}

# Bracket separated modes on log(1 + V * mean(d)), as in the simulations.
optimize_nig_variance <- function(score, V, xx, pi) {
  active <- xx > 0 & pi > 0
  if (!any(active)) return(V)
  dscale <- mean(xx[active])
  grid <- seq(0, max(30, log1p(V * dscale) + 2), length.out = 61)
  scores <- vapply(grid, function(t) score(expm1(t) / dscale), 0.0)
  peaks <- which(scores >= c(-Inf, head(scores, -1)) &
                   scores >= c(utils::tail(scores, -1), -Inf))
  candidates <- c(0, V, expm1(grid[peaks]) / dscale)
  for (k in peaks) {
    opt <- optimize(function(t) -score(expm1(t) / dscale),
                    c(grid[max(1, k - 1)], grid[min(length(grid), k + 1)]))
    candidates <- c(candidates, expm1(opt$minimum) / dscale)
  }
  candidates[which.max(vapply(candidates, score, 0.0))]
}

# =============================================================================
# SINGLE EFFECT UPDATE
#
# High-level function that updates one effect in the SuSiE model.
# Coordinates residual computation, SER, KL divergence, and fitted value updates.
# =============================================================================
#'
#' @param data Data object (individual, ss, or rss_lambda)
#' @param params Validated params object
#' @param model Current SuSiE model object
#' @param l Effect index being updated
#'
#' @return Updated SuSiE model object with new parameters for effect l
#'
#' @keywords internal
#' @noRd
single_effect_update <- function(data, params, model, l, update_fit = TRUE) {

  # Compute Residuals
  model <- compute_residuals(data, params, model, l)

  # Run Single Effect Regression
  model <- single_effect_regression(data, params, model, l)

  if (update_fit) model <- update_fitted_values(data, params, model, l)
  model
}
