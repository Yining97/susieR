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
  if (!identical(key, design$key, num.eq = FALSE)) design <- NULL
  if (is.null(design)) {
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
    design$norm <- design$scale
    if (length(center)) design$norm <- design$scale * attr(X, "scaled:scale")
  }
  list(design = design, r = as.vector(r), s = s)
}

# Propose a joint start for two effects and update each by SER.
two_effect_regression <- function(data, params, model) {
  stats <- compute_ter_statistics(data, model)
  d <- stats$design$d
  r <- stats$r
  s <- stats$s
  lp <- log(model$pi)
  lp[d <= 0] <- -Inf
  if (!length(model$V) || sum(is.finite(lp)) < 2L) return(NULL)

  active <- sum(model$V > 0)
  # For L = 1, add a partner only to the trial.
  if (length(model$V) == 1L) {
    model <- add_null_effect(model, model$V[1L])
    model$KL[2L] <- 0
  }

  # Two empty rows suffice to represent all distinct partial residuals.
  rows <- head(order(model$V, decreasing = TRUE), active + 2L)
  B <- (model$alpha * model$mu)[rows, , drop = FALSE]
  if (!is.null(stats$design$G)) {
    F <- B %*% stats$design$G
  } else if (length(stats$design$center)) {
    Y <- compute_MXt(B, data$X)
    F <- as.matrix(Y %*% data$X)
    F <- sweep(F - tcrossprod(rowSums(Y), stats$design$center),
               2, attr(data$X, "scaled:scale"), "/")
  } else F <- compute_BR(data, B)

  # Old block ELBO relative to removing both rows. Add their cross term once.
  second <- (model$alpha * model$mu2)[rows, , drop = FALSE] %*% d
  kl <- model$KL[rows]
  kl[is.na(kl)] <- 0
  term <- (drop(B %*% r - second / 2) + rowSums(B * F)) / s - kl
  old <- outer(term, term, "+") + tcrossprod(B, F) / s
  q <- ter_search_cpp(stats$design, r, t(F), old, lp, s, active)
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
  # Only the original fixed designs use the bounded second-pass scan.
  if (is.null(stats$design$key)) stats$design$bounds <- q$bounds
  model$runtime$ter <- stats$design
  model
}
