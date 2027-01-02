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
        c("optim", "uniroot", "simple", "none", "EM")) {
      stop("Invalid option for estimate_prior_method: ",
           params$estimate_prior_method)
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

  list(betahat = betahat, shat2 = shat2)
}
compute_ser_statistics.individual <- compute_ser_statistics.ss

calculate_posterior_moments.ss <- function(data, params, model, V, l, ...,
    ser_stats = compute_ser_statistics(data, params, model, l)) {
  if (isTRUE(params$use_NIG)) {
    if (is.null(ser_stats$explained)) ser_stats <- nig_model_stats(params, model)
    moments <- nig_moments(nig_posterior_parameters(ser_stats, V))
    model$rv[l] <- sum(model$alpha[l, ] * moments$rv)
    model$nig$shape[l] <- moments$shape
    model$nig$rate[l, ] <- moments$rate
    model$nig$scale2[l, ] <- moments$scale2
  } else {
    moments <- gaussian_ser_moments(ser_stats$betahat, ser_stats$shat2, V)
  }
  store_ser_moments(model, l, moments)
}
calculate_posterior_moments.individual <- calculate_posterior_moments.rss_lambda <-
  calculate_posterior_moments.ss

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

  ser_res <- apply_ser_lbf(model, lbf, l)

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

# With prior weights, return the mixture log BF.
gaussian_ser_evaluator <- function(betahat, shat2, prior_weights = NULL) {
  s <- shat2
  missing <- !is.finite(betahat) | !is.finite(shat2)
  s[s <= 0] <- .Machine$double.eps
  z2 <- betahat^2 / s
  if (!is.null(prior_weights)) {
    log_pi <- log(prior_weights)
    if (isTRUE(all(s == s[1L]))) s <- s[1L]
  }
  function(V) {
    lbf <- 0.5 * (z2 * (V / (V + s)) - log1p(V / s))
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
apply_ser_lbf <- function(model, lbf, l = NULL) {
  post <- compute_posterior_weights(lbf + log(model$pi))
  if (!is.null(l)) {
    model$alpha[l, ] <- post$alpha
    model$lbf[l] <- post$lbf_model
    model$lbf_variable[l, ] <- lbf
  }
  list(model = model, lbf_model = post$lbf_model)
}

#' Gaussian posterior moments for one SER
#'
#' Plain helper for the common conjugate normal update.
#'
#' @keywords internal
#' @noRd
gaussian_ser_moments <- function(betahat, shat2, V) {
  shrink <- V / (V + shat2)
  post_var <- shrink * shat2
  post_mean <- shrink * betahat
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
#' optimization (`optim` / `uniroot` / `EM` / `simple` /
#' `none`) plus the post-optimization null-threshold check.
#'
#' @param data Data object (e.g., `individual`, `ss`, `rss_lambda`,
#'   or a downstream class such as `mv_individual`, `mf_individual`).
#' @param params Validated params object.
#' @param model Current SuSiE model object.
#' @param ser_stats SER statistics from `compute_ser_statistics`.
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

# Compare in variance units, including the exact null outside any log search.
select_prior_variance <- function(V, V_init, score, check_null_threshold) {
  if (V != V_init && score(V) < score(V_init)) V <- V_init
  if (score(0) + check_null_threshold >= score(V)) 0 else V
}

optimize_gaussian_prior_variance <- function(betahat, shat2, pi, V_init, method,
                                             check_null_threshold = 0) {
  score <- gaussian_ser_evaluator(betahat, shat2, pi)
  if (method == "simple")
    return(select_prior_variance(V_init, V_init, score, check_null_threshold))

  # Missing columns add a constant to the mixture and cannot move its peak.
  active <- pi > 0 & is.finite(betahat) & is.finite(shat2)
  s <- shat2[active]
  s[s <= 0] <- .Machine$double.eps
  b2 <- betahat[active]^2
  # Each BF decreases beyond its own mode.
  modes <- b2 - s
  if (!any(modes > 0)) return(0)
  top <- max(modes)
  if (all(modes == top)) {
    V <- top
  } else if (method == "optim") {
    # Brent on log(1 + V / unit) includes zero and is invariant to units.
    unit <- min(s)
    opt <- optimize(function(t) score(unit * expm1(t)), c(0, log1p(top / unit)),
                    maximum = TRUE, tol = sqrt(.Machine$double.eps))
    V <- if (score(top) >= opt$objective) top else unit * expm1(opt$maximum)
  } else if (method == "uniroot") {
    V <- gaussian_variance_uniroot(b2, s, pi[active], modes, top)
  } else stop("Invalid option for estimate_prior_method: ", method)
  select_prior_variance(V, V_init, score, check_null_threshold)
}

# For c = min(shat2), t = c/(c+V), H(t) = score(V) - log(t)/2 is convex:
# it is log-sum-exp of terms const - log(1+d*t)/2 - betahat^2*t/(2*c*(1+d*t)),
# d = shat2/c - 1 >= 0. A chord of H plus log(t)/2 bounds the entire interval.
gaussian_variance_uniroot <- function(b2, s, pi, modes, top) {
  unit <- min(s)
  # Center each log BF at its own mode to avoid subtracting large log BFs.
  peaks <- pmax(modes, 0)
  base <- s + peaks
  height <- log(pi) + 0.5 * (peaks / s - log1p(peaks / s))
  height <- height - max(height)
  ratio <- b2 / base
  if (all(s == unit)) s <- unit
  point <- function(v) {
    y <- s + v
    change <- log(base / y) - (peaks - v) / y * ratio
    post <- compute_posterior_weights(height + 0.5 * change)
    g <- (modes - v) / y / y
    c(v, post$lbf_model, sum(post$alpha * g))
  }
  slope <- function(v) point(v)[3]
  best <- peak <- point(0)
  search <- function(left, right) {
    a <- left[1]
    b <- right[1]
    # A bracket gives one stationary point, not necessarily the only one.
    # Split there for full location accuracy; otherwise bisect log(unit + V).
    root <- left[3] > 0 && right[3] < 0
    if (root) {
      v <- uniroot(slope, c(a, b), f.lower = left[3], f.upper = right[3],
                   tol = .Machine$double.xmin)$root
      root <- v > a && v < b
    }
    if (!root) {
      # Maximize the chord bound analytically. k = t(b)/t(peak);
      # outside (t(b)/t(a), 1) the maximum is at an endpoint.
      d <- (b - a) / (unit + a)
      k <- (log1p(d) + 2 * (right[2] - left[2])) / d
      if (k >= 1 || k <= 1 / (1 + d)) return()
      upper <- right[2] + (k - 1 - log(k)) / 2
      if (upper <= best[2] + .Machine$double.eps * max(1, abs(best[2]))) return()
      v <- a + (b - a) / (1 + sqrt(1 + d))
      if (v <= a || v >= b) return()
    }
    mid <- point(v)
    if (root) mid[3] <- 0
    if (mid[2] > best[2]) best <<- mid
    if (mid[3] == 0 && mid[2] > peak[2]) peak <<- mid
    search(mid, right)
    search(left, mid)
  }

  left <- best
  right <- point(top)
  if (right[2] > best[2]) best <- right
  if (right[3] == 0 && right[2] > peak[2]) peak <- right
  search(left, right)
  # Near a smooth maximum, distinct V can round to the same log-sum-exp.
  roundoff <- .Machine$double.eps * (1 + abs(best[2]) + log(length(modes)))
  if (peak[2] >= best[2] - roundoff) peak[1] else best[1]
}

# Generic scalar objectives from downstream models have no Gaussian bounds.
optimize_scalar_prior_variance <- function(V_init, estimate_prior_method, score,
                                           scale = 1, check_null_threshold = 0) {
  if (estimate_prior_method == "none") return(V_init)
  V <- V_init
  if (estimate_prior_method %in% c("optim", "uniroot")) {
    bounds <- c(-30, 15)
    objective <- function(t) score(scale * exp(t))
    if (estimate_prior_method == "optim") {
      opt <- optimize(objective, bounds, maximum = TRUE, tol = sqrt(.Machine$double.eps))
      V <- scale * exp(opt$maximum)
    } else {
      gradient <- function(t) {
        h <- max(abs(t) * 1e-4, 1e-8)
        (objective(t + h) - objective(t - h)) / (2 * h)
      }
      V <- tryCatch(scale * exp(uniroot(gradient, bounds, extendInt = "yes")$root),
                    error = function(e) V_init)
    }
  } else if (estimate_prior_method != "simple") {
    stop("Invalid option for estimate_prior_method: ", estimate_prior_method)
  }
  select_prior_variance(V, V_init, score, check_null_threshold)
}

# Decrease in KL at fixed posterior for an EM variance ratio d = Vnew / V.
em_kl_gain <- function(d) (d - 1 - log(d)) / 2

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
  fast <- method != "EM" && (fixed_design(data) || (!nig && identical(class(data)[1], "ss_mixture")))
  scale <- prior_variance_scale(model)
  if (fast) {
    # Only consecutive, identical variance searches can share an optimum.
    key <- list(V_init, ser_stats, model$pi, method, scale, params$check_null_threshold)
    last <- model$runtime$prior_opt
    if (identical(last$key, key, num.eq = FALSE))
      return(list(V = last$V, model = model))

    if (nig) score <- nig_ser_evaluator(ser_stats, model$pi)
  } else {
    score <- function(V) loglik(data, params, model, V, ser_stats)
  }

  if (fast && !nig) {
    V <- optimize_gaussian_prior_variance(ser_stats$betahat, ser_stats$shat2,
                                          model$pi, V_init, method, params$check_null_threshold)
  } else if (nig && method == "optim") {
    V <- optimize_nig_variance(score, V_init, model$predictor_weights, model$pi)
  } else if (method == "EM") {
    V <- em_update_prior_variance(data, params, model, alpha, moments, V_init)
    if (isTRUE(params$pair_updates) && V > 0 && V_init > 0)
      model$KL[l] <- model$KL[l] - em_kl_gain(V / V_init)
  } else {
    V <- optimize_scalar_prior_variance(V_init, method, score, scale, params$check_null_threshold)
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

  model <- if (!is.null(model$pair) && l %in% model$pair$rows)
    paired_effect_regression(data, params, model, l)
  else
    single_effect_regression(data, params, model, l)

  if (update_fit) model <- update_fitted_values(data, params, model, l)
  model
}
