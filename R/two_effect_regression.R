# Propose one joint restart at a converged Gaussian SS fit. The two SERs
# update all SNPs, and only their actual ELBO gain can restart IBSS.
two_effect_regression <- function(data, params, model) {
  lp <- log(model$pi)
  lp[model$predictor_weights == 0] <- -Inf
  if (!length(model$V) || sum(is.finite(lp)) < 2L) return(NULL)

  active <- sum(model$V > 0)
  # For L = 1, add a partner only to the trial. Its old ELBO contribution is zero.
  if (length(model$V) == 1L) {
    model <- add_null_effect(model, model$V[1L])
    model$KL[2L] <- 0
  }

  # Two empty rows suffice to represent all distinct partial residuals.
  rows <- head(order(model$V, decreasing = TRUE), active + 2L)
  B <- (model$alpha * model$mu)[rows, , drop = FALSE]
  F <- compute_BR(data, B)
  r <- as.vector(data$Xty - model$XtXr)
  s <- model$sigma2

  # Old block ELBO relative to removing both rows. Add their cross term once.
  second <- (model$alpha * model$mu2)[rows, , drop = FALSE] %*% model$predictor_weights
  term <- (drop(B %*% r - second / 2) + rowSums(B * F)) / s - model$KL[rows]
  old <- outer(term, term, "+") + tcrossprod(B, F) / s

  G <- data$XtX
  if (is.integer(G)) storage.mode(G) <- "double"
  bounds <- model$runtime$ter_bounds
  if (is.null(bounds)) bounds <- ter_bounds_cpp(G)
  q <- ter_search_cpp(G, r, t(F), old, lp, s, active, bounds)
  if (!length(q)) return(NULL)

  # Only the partner needs a point start. The first SER removes row a itself.
  a <- rows[q$a]
  b <- rows[q$b]
  if (params$estimate_prior_variance) {
    V <- expand_scaled_prior_variance(params$scaled_prior_variance,
                                      get_var_y(data), length(model$V))
    model$V[c(a, b)] <- V[c(a, b)]
  }
  model$alpha[b, ] <- 0
  model$alpha[b, q$j] <- 1
  model$mu[b, q$j] <- q$beta
  model$XtXr <- model$XtXr - F[q$b, ] + G[, q$j] * q$beta
  model <- single_effect_update(data, params, model, a)
  model <- single_effect_update(data, params, model, b)
  elbo <- get_objective(data, params, model)
  if (!is.finite(elbo) || elbo <= model$runtime$prev_elbo + params$tol) return(NULL)

  model$runtime <- list(prev_elbo = elbo, prev_alpha = model$alpha, ter_bounds = bounds)
  model$converged <- FALSE
  model$convergence_reason <- NULL
  model
}
