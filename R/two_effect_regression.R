# Each method supplies the quadratic form and residual score for the pair search.
compute_ter_statistics <- function(data, model) UseMethod("compute_ter_statistics")

compute_ter_statistics.individual <- function(data, model) {
  ter_inputs(compute_XtX(data$X), compute_Xty(data$X, data$y - model$Xr),
             model$sigma2, model$runtime$ter)
}

compute_ter_statistics.ss <- function(data, model) {
  ter_inputs(if (is.null(data$X)) data$XtX else crossprod(data$X),
             data$Xty - model$XtXr, model$sigma2, model$runtime$ter)
}

compute_ter_statistics.ss_mixture <- function(data, model) {
  if (is.null(data$panel_R)) return(NextMethod())
  w <- get_mixture_omega(data, model)
  G <- data$nm1 * Reduce("+", Map(`*`, w, data$panel_R))
  ter_inputs(G, data$Xty - model$XtXr, model$sigma2)
}

compute_ter_statistics.rss_lambda <- function(data, model) {
  e <- get_eigen_R(data, model)
  G <- e$vectors %*% ((e$values^2 * compute_Dinv(model, data)) * t(e$vectors))
  ter_inputs(G, crossprod(model$SinvRj, data$z - model$Rz), 1)
}

# For a fixed design, form G and its search bounds once per fit.
ter_inputs <- function(G, r, s, design = NULL) {
  if (is.null(design)) {
    G <- as.matrix(G)
    if (is.integer(G)) storage.mode(G) <- "double"
    design <- list(G = G, bounds = ter_bounds_cpp(G))
  }
  list(design = design, r = as.vector(r), s = s)
}

# Propose a joint start for two effects and update each by SER.
two_effect_regression <- function(data, params, model) {
  stats <- compute_ter_statistics(data, model)
  G <- stats$design$G
  r <- stats$r
  s <- stats$s
  lp <- log(model$pi)
  lp[diag(G) <= 0] <- -Inf
  if (!length(model$V) || sum(is.finite(lp)) < 2L) return(NULL)

  active <- sum(model$V > 0)
  # For L = 1, add a partner only to the trial.
  if (length(model$V) == 1L) {
    model <- add_null_effect(model, model$V[1L])
    model$KL[2L] <- 0
    if (!is.null(model$slot_weights)) model$slot_weights[2L] <- 1
  }

  # Two empty rows suffice to represent all distinct partial residuals.
  rows <- head(order(model$V, decreasing = TRUE), active + 2L)
  w <- get_slot_weights(model)[rows]
  B <- w * (model$alpha * model$mu)[rows, , drop = FALSE]
  F <- B %*% G

  # Old block ELBO relative to removing both rows. Add their cross term once.
  second <- (model$alpha * model$mu2)[rows, , drop = FALSE] %*% diag(G)
  kl <- model$KL[rows]
  kl[is.na(kl)] <- 0
  term <- (drop(B %*% r - w * second / 2) + rowSums(B * F)) / s - kl
  old <- outer(term, term, "+") + tcrossprod(B, F) / s
  q <- ter_search_cpp(G, r, t(F), old, lp, s, active, stats$design$bounds)
  if (!length(q)) return(NULL)

  # Only the partner needs a point start. The first SER removes row a itself.
  a <- rows[q$a]
  b <- rows[q$b]
  if (params$estimate_prior_variance) {
    V <- expand_scaled_prior_variance(params$scaled_prior_variance,
                                      get_var_y(data), length(model$V))
    model$V[c(a, b)] <- V[c(a, b)]
  }
  model <- compute_residuals(data, params, model, b)
  model$alpha[b, ] <- 0
  model$alpha[b, q$j] <- 1
  model$mu[b, q$j] <- q$beta
  model <- update_fitted_values(data, params, model, b)
  model <- single_effect_update(data, params, model, a)
  model <- single_effect_update(data, params, model, b)
  model$runtime$ter <- stats$design
  model
}
