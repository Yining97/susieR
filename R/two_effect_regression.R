# TER proposal ----

# Each method supplies the quadratic form and residual score for the pair search.
compute_ter_statistics <- function(data, model) UseMethod("compute_ter_statistics")

compute_ter_statistics.individual <- function(data, model) {
  if (!is.null(attr(data$X, "matrix.type")))
    stop("TER requires an explicit design matrix for individual data.")
  ter_inputs(NULL, residual_crossprod(data, model, data$y - model$Xr), model$sigma2,
             model$runtime$ter, data$X, attr(data$X, "scaled:center"))
}

compute_ter_statistics.ss <- function(data, model) {
  ter_inputs(data$XtX, data$Xty - model$XtXr, model$sigma2,
             model$runtime$ter, data$X)
}

compute_ter_statistics.ss_mixture <- function(data, model) {
  if (is.null(data$panel_R)) return(NextMethod())
  w <- get_mixture_omega(data, model)
  ter_inputs(data$nm1 * Reduce("+", Map(`*`, w, data$panel_R)),
             data$Xty - model$XtXr, model$sigma2, model$runtime$ter,
             key = list(data$panel_R, data$nm1, w))
}

compute_ter_statistics.rss_lambda <- function(data, model) {
  e <- get_eigen_R(data, model)
  Dinv <- compute_Dinv(model, data)
  ter_inputs(e$vectors %*% ((e$values^2 * Dinv) * t(e$vectors)),
             crossprod(model$SinvRj, data$z - model$Rz), 1,
             model$runtime$ter, key = list(e, Dinv))
}

# Request two columns, or the cross-products between two column ranges.
ter_sparse <- function(X) {
  force(X)
  function(i, j, a, b) {
    if (missing(a)) return(as.numeric(X[, c(i, j)]))
    left <- X[, i:a, drop = FALSE]
    right <- if (i == j && a == b) left else X[, j:b, drop = FALSE]
    as.numeric(crossprod(left, right))
  }
}

ter_inputs <- function(G, r, s, design = NULL, X = NULL, center = NULL, key = NULL) {
  # G is lazy: only materialize a new matrix when its inputs change.
  if (is.null(design) || !identical(key, design$key, num.eq = FALSE)) {
    if (is.null(X)) {
      G <- as.matrix(G)
      if (is.integer(G)) storage.mode(G) <- "double"
      d <- diag(G)
      design <- list(G = G, n = 0L, d = d)
      design$key <- key
    } else {
      d <- attr(X, "d")
      if (is.integer(X)) storage.mode(X) <- "double"
      design <- list(X = if (is.matrix(X)) X else ter_sparse(X),
                     n = nrow(X), d = d)
    }
    design$center <- as.numeric(center)
    design$scale <- sqrt(ifelse(d > 0, d, 1))
    design$norm <- if (length(center)) design$scale * attr(X, "scaled:scale") else design$scale
  }
  list(design = design, r = as.vector(r), s = s)
}

ter_row_cost <- function(model, rows, d, s) {
  second <- (model$alpha[rows, ] * model$mu2[rows, ]) %*% d
  kl <- model$KL[rows]
  kl[is.na(kl)] <- 0
  kl + drop(second) / (2 * s)
}

propose_ter_refinement <- function(data, params, model) {
  stats <- compute_ter_statistics(data, model)
  design <- stats$design
  r <- stats$r
  s <- stats$s
  lp <- log(model$pi)
  lp[design$d <= 0] <- -Inf
  if (!length(model$V) || sum(is.finite(lp)) < 2L) return(NULL)

  active <- sum(model$V > 0)
  # For L = 1, add a partner only to the trial.
  if (length(model$V) == 1L) model <- add_null_effect(model, model$V[1L])

  # Two empty rows suffice to represent all distinct partial residuals.
  rows <- head(order(model$V, decreasing = TRUE), active + 2L)
  B <- model$alpha[rows, ] * model$mu[rows, ]
  if (!is.null(design$G)) {
    F <- B %*% design$G
  } else if (length(design$center)) {
    Y <- compute_MXt(B, data$X)
    F <- as.matrix(Y %*% data$X)
    F <- sweep(F - tcrossprod(rowSums(Y), design$center),
               2, attr(data$X, "scaled:scale"), "/")
  } else F <- compute_BR(data, B)

  # Rank proposals by their estimated ELBO gains.
  cost <- ter_row_cost(model, rows, design$d, s)
  gram <- tcrossprod(B, F)
  term <- (drop(B %*% r) + diag(gram)) / s - cost
  old <- outer(term, term, "+") + gram / s
  q <- ter_search_cpp(design, r, t(F), old, lp, s, active)
  if (!length(q)) return(NULL)

  selected <- c(q$a, q$b)
  rows <- rows[selected]
  margin <- if (params$pair_updates) pair_margin(data, model, rows, cost[selected]) else 0
  if (params$estimate_prior_variance) {
    V <- expand_scaled_prior_variance(params$scaled_prior_variance,
                                      get_var_y(data), length(model$V))
    model$V[rows] <- V[rows]
  }
  # The first row conditions on its partner's joint least-squares estimate.
  b <- rows[2]
  sites <- seq_along(lp)
  model$pair <- NULL
  model <- compute_residuals(data, params, model, b)
  model$alpha[b, ] <- sites == q$j
  model$mu[b, q$j] <- q$beta
  model <- update_fitted_values(data, params, model, b)
  if (params$pair_updates && all(model$V[rows] > 0)) {
    model$pair <- initialize_pair(data, model, rows, sites == q$i)
    if (is.null(model$pair)) return(list(trial = NULL, margin = margin))
    model$KL[b] <- NA_real_
  }
  for (l in rows) model <- single_effect_update(data, params, model, l)
  # Only the original fixed designs use the bounded second-pass scan.
  if (is.null(design$key)) design$bounds <- q$bounds
  model$runtime$ter <- design

  list(trial = model, margin = margin)
}

# Paired posterior updates ----

# Posterior dependence of two effects. Cross is rho * (alpha_a u_a)' G (alpha_b u_b).
pair_product <- function(data, v) {
  if (inherits(data, "individual")) compute_Xty(data$X, compute_Xb(data$X, v))
  else compute_Rv(data, v)
}

pair_entropy <- function(rho) log1p(-rho^2) / 2

# Keep the marginal KL in model$KL. The joint entropy enters the ELBO once.
set_effect_scale <- function(model, l, u, mu2 = model$mu[l, ]^2 + u^2) {
  a <- model$alpha[l, ]
  V <- model$V[l]
  j <- a > 0
  model$mu2[l, ] <- mu2
  kl <- (mu2[j] / V - 1 - log(u[j]^2 / V)) / 2
  model$KL[l] <- sum(a[j] * (log(a[j]) - log(model$pi[j]) + kl))
  model
}

initialize_pair <- function(data, model, rows, alpha_a = model$alpha[rows[1], ]) {
  b <- rows[2]
  s <- model$sigma2
  sd <- function(l) sqrt(1 / (1 / model$V[l] + model$predictor_weights / s))
  ub <- sd(b) * ifelse(model$mu[b, ] < 0, -1, 1)
  g <- pair_product(data, model$alpha[b, ] * ub)
  ua <- sd(rows[1]) * ifelse(g > 0, -1, 1)
  r <- -sum(alpha_a * ua * g) / s
  if (!is.finite(r) || r >= 1) return(NULL)
  u <- rbind(ua, ub) / sqrt(1 - r^2)
  list(rows = rows, u = u, rho = r, cross = -s * r^2 / (1 - r^2))
}

# ELBO gain from pairing the current rows at their fitted means and locations.
pair_margin <- function(data, model, rows, cost) {
  if (any(model$V[rows] <= 0) || anyNA(model$KL[rows])) return(0)
  s <- model$sigma2
  correction <- function(p) if (is.null(p)) 0 else pair_entropy(p$rho) - p$cross / s
  pair <- initialize_pair(data, model, rows)
  if (is.null(pair)) return(Inf)
  for (k in 1:2) model <- set_effect_scale(model, rows[k], pair$u[k, ])
  change <- sum(cost - ter_row_cost(model, rows, model$predictor_weights, s))
  max(0, change + correction(pair) - correction(model$pair))
}

# KL of the partner marginal against its SER posterior with both rows removed.
partner_kl <- function(data, model, b, u) {
  if (is.na(model$KL[b])) model <- set_effect_scale(model, b, u)
  d <- model$predictor_weights
  s <- model$sigma2
  mean_b <- model$alpha[b, ] * model$mu[b, ]
  g <- effect_product(data, model, b, mean_b)
  if (inherits(data, "individual")) g <- compute_Xty(data$X, g)
  r <- model$residuals + g
  log_bf <- gaussian_ser_evaluator(r / d, s / d, model$pi)(model$V[b])
  log_bf - sum(r * mean_b) / s + ter_row_cost(model, b, d, s)
}

# One coordinate of the coupled posterior, conditional on its partner.
paired_effect_regression <- function(data, params, model, l) {
  p <- model$pair
  k <- match(l, p$rows)
  other <- 3L - k
  V <- model$V[l]
  s <- model$sigma2
  b <- p$rows[other]
  t <- pair_product(data, model$alpha[b, ] * p$u[other, ]) / s
  w <- 1 / (1 / V + model$predictor_weights / s)
  score <- model$residuals / s
  mu <- w * score
  sd <- sqrt(w)
  x <- p$rho * abs(t) * sd
  f <- (sqrt(x^2 + 4) + x) / 2
  u <- ifelse(t > 0, -1, 1) * sd * f
  lbf <- (log(w / V) + score * mu) / 2
  shift <- x * f / 2
  log_f <- log(f)
  post <- compute_posterior_weights(log(model$pi) + lbf + shift + log_f)
  h <- -sum(post$alpha * u * t)
  rho <- 2 * h / (1 + sqrt(1 + 4 * h^2))
  mu2 <- mu^2 + u^2
  Vnew <- sum(post$alpha * mu2)
  gain <- post$lbf_model + em_kl_gain(Vnew / V) +
    (rho - p$rho) * h + pair_entropy(rho)
  if (gain <= 0) return(clear_effects(params, model, l))
  # The conditional BF uses the partner-only SER as its null.
  offset <- pair_entropy(p$rho) - partner_kl(data, model, b, p$u[other, ])
  model$pair$rho <- rho
  model$pair$cross <- -s * rho * h
  model$pair$u[k, ] <- u
  model$alpha[l, ] <- post$alpha
  model$mu[l, ] <- mu
  model$lbf_variable[l, ] <- lbf + shift + log_f + offset
  model$lbf[l] <- post$lbf_model + offset
  model$V[l] <- Vnew
  set_effect_scale(model, l, u, mu2)
}
