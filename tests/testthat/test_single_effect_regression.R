context("Single Effect Regression")

# ---- single_effect_regression structure and validity ----

test_that("single_effect_regression returns required fields with correct dimensions", {
  setup <- setup_individual_data(n = 100, p = 50, L = 5)
  l <- 1
  setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)

  result <- single_effect_regression(setup$data, setup$params, setup$model, l)

  expect_type(result, "list")
  for (field in c("alpha", "mu", "mu2", "lbf", "lbf_variable", "V")) {
    expect_true(field %in% names(result), label = paste("field", field))
  }
  p <- setup$data$p
  expect_length(result$alpha[l, ], p)
  expect_length(result$mu[l, ], p)
  expect_length(result$mu2[l, ], p)
  expect_length(result$lbf_variable[l, ], p)
  expect_length(result$lbf[l], 1)
  expect_length(result$V[l], 1)
  expect_equal(sum(result$alpha[l, ]), 1, tolerance = 1e-10)
  expect_true(all(result$alpha[l, ] >= 0 & result$alpha[l, ] <= 1))
  expect_gte(result$V[l], 0)
  expect_true(is.finite(result$V[l]))
})

# ---- estimate_prior_method variants ----

test_that("single_effect_regression runs all valid estimate_prior_method values", {
  methods <- c("optim", "uniroot", "EM", "simple", "none")
  for (method in methods) {
    setup <- setup_individual_data(n = 100, p = 50, L = 5)
    setup$params$estimate_prior_method <- method
    l <- 1
    setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)

    result <- single_effect_regression(setup$data, setup$params, setup$model, l)

    expect_gte(result$V[l], 0, label = paste("V >= 0 for method", method))
    expect_equal(sum(result$alpha[l, ]), 1, tolerance = 1e-10,
                 label = paste("alpha sums to 1 for method", method))
  }
})

test_that("single_effect_regression rejects invalid estimate_prior_method", {
  setup <- setup_individual_data(n = 100, p = 50, L = 5)
  setup$params$estimate_prior_method <- "invalid_method"
  l <- 1
  setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)

  expect_error(
    single_effect_regression(setup$data, setup$params, setup$model, l),
    "Invalid option for estimate_prior_method: invalid_method"
  )
})

# ---- single_effect_update ----

test_that("single_effect_update produces valid posterior and Xr for all effects", {
  setup <- setup_individual_data(n = 100, p = 50, L = 5)

  for (l in 1:setup$params$L) {
    updated <- single_effect_update(setup$data, setup$params, setup$model, l)
    expect_equal(sum(updated$alpha[l, ]), 1, tolerance = 1e-10,
                 label = paste("alpha sums to 1 for l =", l))
    expect_gte(updated$V[l], 0, label = paste("V >= 0 for l =", l))
    expect_gte(updated$KL[l], -1e-6, label = paste("KL >= 0 for l =", l))
    expect_true("lbf" %in% names(updated))
    expect_true("lbf_variable" %in% names(updated))
    expect_true("Xr" %in% names(updated))
  }
})

# ---- posterior moment properties ----

test_that("SER posterior variance is non-negative (E[b^2] - (E[b])^2 >= 0)", {
  setup <- setup_individual_data(n = 100, p = 50, L = 5)
  l <- 1
  setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)
  result <- single_effect_regression(setup$data, setup$params, setup$model, l)

  post_second_moment <- sum(result$alpha[l, ] * result$mu2[l, ])
  post_mean_squared  <- sum(result$alpha[l, ] * result$mu[l, ])^2
  expect_gte(post_second_moment - post_mean_squared, -1e-10)
})

test_that("SER log Bayes factors and posterior moments are all finite", {
  setup <- setup_individual_data(n = 100, p = 50, L = 5)
  l <- 1
  setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)
  result <- single_effect_regression(setup$data, setup$params, setup$model, l)

  expect_true(all(is.finite(result$lbf_variable[l, ])))
  expect_true(is.finite(result$lbf[l]))
  expect_true(all(is.finite(result$mu[l, ])))
  expect_true(all(is.finite(result$mu2[l, ])))
  expect_true(all(result$mu2[l, ] >= 0))
})

# ---- signal detection ----

test_that("SER with strong signal estimates positive V", {
  set.seed(123)
  n <- 100; p <- 50
  base_data <- generate_base_data(n, p, k = 1, signal_sd = 10, seed = NULL)
  X <- set_X_attributes(base_data$X, center = TRUE, scale = TRUE)
  y <- base_data$y - mean(base_data$y)
  data   <- structure(list(X = X, y = y, n = n, p = p, mean_y = mean(base_data$y)),
                      class = "individual")
  params <- create_base_params(L = 1, p = p, additional_params = list(
    estimate_prior_method = "optim", use_NIG = FALSE, check_null_threshold = 0.1))
  model  <- create_base_model(L = 1, p = p, n = n, X_attr = attr(X, "d"))
  model  <- compute_residuals.individual(data, params, model, 1)
  result <- single_effect_regression(data, params, model, 1)

  expect_gt(result$V, 0.1)
})

test_that("SER with no signal estimates V = 0 (null prior wins)", {
  set.seed(456)
  n <- 100; p <- 50
  base_data <- generate_base_data(n, p, k = 0, seed = NULL)
  X <- set_X_attributes(base_data$X, center = TRUE, scale = TRUE)
  y <- base_data$y - mean(base_data$y)
  data   <- structure(list(X = X, y = y, n = n, p = p, mean_y = mean(base_data$y)),
                      class = "individual")
  params <- create_base_params(L = 1, p = p, additional_params = list(
    estimate_prior_method = "optim", use_NIG = FALSE, check_null_threshold = 0.1))
  model  <- create_base_model(L = 1, p = p, n = n, X_attr = attr(X, "d"))
  model  <- compute_residuals.individual(data, params, model, 1)
  result <- single_effect_regression(data, params, model, 1)

  expect_equal(result$V, 0, tolerance = 1e-10)
})

# ---- edge case: single variable ----

test_that("SER with p=1 assigns all probability to the only variable", {
  setup <- setup_individual_data(n = 100, p = 1, L = 1)
  l <- 1
  setup$model$alpha         <- matrix(1, 1, 1)
  setup$model$mu            <- matrix(0, 1, 1)
  setup$model$mu2           <- matrix(0, 1, 1)
  setup$model$V             <- 1
  setup$model$pi            <- 1
  setup$model$predictor_weights <- attr(setup$data$X, "d")
  setup$model$lbf           <- 0
  setup$model$lbf_variable  <- matrix(0, 1, 1)
  setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)

  result <- single_effect_regression(setup$data, setup$params, setup$model, l)

  expect_length(result$alpha, 1)
  expect_equal(result$alpha[1], 1, tolerance = 1e-10)
  expect_gte(result$V, 0)
})

# ---- gaussian_ser_lbf ----

test_that("gaussian_ser_lbf matches Wakefield ABF formula", {
  betahat <- 0.5; shat2 <- 0.1; V <- 1.0
  expected <- -0.5 * log(1 + V / shat2) +
    0.5 * betahat^2 * V / (shat2 * (V + shat2))
  expect_equal(gaussian_ser_lbf(betahat, shat2, V), expected, tolerance = 1e-8)
})

test_that("gaussian_ser_lbf returns 0 for non-finite betahat or shat2", {
  expect_equal(gaussian_ser_lbf(Inf,  0.1, 1.0), 0)
  expect_equal(gaussian_ser_lbf(NA,   0.1, 1.0), 0)
  expect_equal(gaussian_ser_lbf(0.5,  NA,  1.0), 0)
  expect_equal(gaussian_ser_lbf(0.5, -Inf, 1.0), 0)
})

test_that("gaussian_ser_lbf clips shat2 to machine epsilon to avoid -Inf", {
  lbf <- gaussian_ser_lbf(0.5, 0, 1.0)
  expect_true(is.finite(lbf))
  expect_gt(lbf, 0)
})

# ---- gaussian_ser_moments ----

test_that("gaussian_ser_moments matches conjugate normal posterior", {
  betahat <- 0.5; shat2 <- 0.1; V <- 1.0
  post_var  <- V * shat2 / (V + shat2)
  post_mean <- post_var / shat2 * betahat
  m <- gaussian_ser_moments(betahat, shat2, V)
  expect_equal(m$post_mean,  post_mean,              tolerance = 1e-8)
  expect_equal(m$post_mean2, post_var + post_mean^2, tolerance = 1e-8)
})

test_that("gaussian_ser_moments zeros out non-finite entries", {
  m <- gaussian_ser_moments(c(0.5, Inf, NA), c(0.1, 0.2, 0.3), V = 1.0)
  expect_equal(m$post_mean[2:3],  c(0, 0))
  expect_equal(m$post_mean2[2:3], c(0, 0))
})

# ---- gaussian_ser_posterior_e_loglik ----

test_that("gaussian_ser_posterior_e_loglik computes expected log-likelihood", {
  alpha <- c(0.3, 0.2, 0.5)
  mu    <- c(0.1, -0.2, 0.0)
  mu2   <- c(0.1^2 + 0.01, 0.2^2 + 0.02, 0.03)
  bh    <- c(0.5, -1.2, 0.0)
  sh2   <- c(0.1, 0.2, 0.3)
  e     <- gaussian_ser_posterior_e_loglik(alpha, mu, mu2, bh, sh2)
  expected <- -0.5 * sum((-2 * (alpha * mu) * bh + alpha * mu2) / sh2)
  expect_equal(e, expected, tolerance = 1e-8)
})

test_that("gaussian_ser_posterior_e_loglik ignores non-finite shat2 entries", {
  alpha <- c(0.5, 0.5)
  mu    <- c(0.1, 0.2)
  mu2   <- c(0.02, 0.05)
  bh    <- c(0.5, 1.0)
  sh2   <- c(0.1, Inf)
  e_full  <- gaussian_ser_posterior_e_loglik(alpha, mu, mu2, bh, sh2)
  e_first <- gaussian_ser_posterior_e_loglik(alpha[1], mu[1], mu2[1], bh[1], sh2[1])
  expect_equal(e_full, e_first, tolerance = 1e-8)
})

test_that("Gaussian variance estimates respect the initial value and null threshold", {
  expect_identical(select_prior_variance(1, 2, function(v) -(v - 2)^2, 0), 2)
  for (method in c("optim", "uniroot")) {
    fit <- function(b, threshold = 0)
      optimize_gaussian_prior_variance(b, 2, 1, 1, method, threshold)
    expect_identical(fit(2), 2)
    expect_identical(fit(2, threshold = 1), 0)
    expect_identical(fit(0), 0)
  }
})

test_that("uniroot sums directions before mixing and ignores null directions", {
  # Isotropic covariance: the optimum is mean(b^2) - s, not max(b^2) - s.
  b <- rbind(c(3, 1, 0), c(0, 0, 0), c(100, 100, 0))
  s <- rbind(c(1, 1, Inf), rep(Inf, 3), rep(1, 3))
  V <- optimize_gaussian_prior_variance(b, s, c(.7, .3, 0), 1, "uniroot")
  expect_equal(V, 4, tolerance = .Machine$double.eps)
  expect_identical(optimize_gaussian_prior_variance(b, s, c(.7, .3, 0), 1,
                                                    "uniroot", 10), 0)
})

test_that("a constant response with known residual variance has no active effects", {
  X <- matrix(seq_len(20) * 1.0, 5)
  for (estimate in c(TRUE, FALSE)) {
    fit <- susie(X, rep(0, 5), L = 1, residual_variance = 2,
                 estimate_residual_variance = FALSE, estimate_prior_variance = estimate)
    expect_identical(fit$V, 0)
    expect_true(all(fit$pip == 0))
  }
})

test_that("trimming an estimated effect updates fitted values", {
  set.seed(157)
  X <- matrix(rnorm(160), 80)
  y <- X[, 1] + rnorm(80)
  expect_gt(susie(X, y, L = 1)$V, 0)
  fit <- susie(X, y, L = 1, prior_tol = 2)
  expect_identical(fit$V, 0)
  expect_identical(fit$fitted, rep(mean(y), 80))
  expect_identical(predict(fit, newx = X), fit$fitted)
})

test_that("optim defaults to Brent and uniroot locates the nonzero peak", {
  z <- c(sqrt(12), rep(0, 99))
  default <- susie_ser(z, coverage = NULL)
  score <- gaussian_ser_evaluator(z, rep(1, 100), rep(.01, 100))
  brent <- optimize(function(t) score(expm1(t)), c(0, log1p(max(z^2 - 1))),
                    maximum = TRUE, tol = sqrt(.Machine$double.eps))
  expect_identical(default$V, expm1(brent$maximum))
  expect_identical(default$V, susie_ser(z, estimate_prior_method = "optim", coverage = NULL)$V)

  fit <- susie_ser(z, estimate_prior_method = "uniroot", coverage = NULL)
  # With common s = 1, r = V/(1+V), BF = sqrt(1-r) * (.99 + .01 exp(6r)).
  r <- fit$V / (1 + fit$V)
  expect_gt(fit$lbf, 0.023)
  expect_equal(12 * (1 - r), 1 + 99 * exp(-6 * r), tolerance = 4 * .Machine$double.eps)
  for (method in c("optim", "uniroot")) {
    inf <- susie_ss(500 * diag(100), sqrt(500) * z, 500, n = 501,
                    L = 1, unmappable_effects = "inf", estimate_prior_method = method)
    expect_gt(inf$pip[1], 0.68)
  }
  lambda <- susie_rss_lambda(z, diag(100), lambda = 0, L = 1,
                             estimate_prior_method = "uniroot", coverage = NULL)
  expect_identical(lambda$V, fit$V)
})

test_that("Gaussian mixtures find either of two separated interior maxima", {
  for (s in list(c(1e-4, 1), c(1, 1e5))) {
    left <- s[1] < 1
    pi <- if (left) c(.52, .48) else c(.45, .55)
    b <- sqrt(s) * if (left) 4 else 3
    score <- gaussian_ser_evaluator(b, s, pi)
    V <- optimize_gaussian_prior_variance(b, s, pi, 0, "uniroot")
    expect_true(if (left) V < .01 else V > 1e5)
    weights <- pi * dnorm(b, sd = sqrt(s + V)) / dnorm(b, sd = sqrt(s))
    slope <- weighted.mean((b^2 - s - V) / (s + V)^2, weights)
    expect_lte(abs(V * slope), .Machine$double.eps)
    # Independent normal-density ratio over both modes.
    grid <- exp(seq(log(min(s)) - 4, log(max(s)) + 4, length.out = 1001))
    bf <- vapply(grid, function(v)
      sum(pi * dnorm(b, sd = sqrt(s + v)) / dnorm(b, sd = sqrt(s))), 0.0)
    expect_gt(score(V), log(max(bf)))
  }
})

test_that("zero and tiny prior probabilities are not inflated", {
  for (w in c(0, 1e-30)) {
    fit <- susie_ser(c(0, 10), prior_weights = c(1, w), coverage = NULL)
    expect_identical(fit$V, 0)
    expect_equal(fit$alpha[1, 2], w, tolerance = 1e-14)
  }
})

test_that("predictor units do not truncate the Gaussian search", {
  fit <- susie_ss(1e-8 * diag(2), c(5e-8, 0), 1e-6, n = 101, L = 1,
                  standardize = FALSE, residual_variance = 1e-8,
                  estimate_residual_variance = FALSE, check_prior = TRUE)
  expect_gt(fit$V, 23.99)
  expect_gt(fit$pip[1], .99)
})

test_that("Gaussian prior search is invariant to the response units", {
  fit <- function(a) {
    b <- a * c(0.3, -0.1)
    s <- a^2 * c(0.01, 0.02)
    optimize_gaussian_prior_variance(b, s, c(.5, .5), 0, "uniroot") / a^2
  }
  ref <- fit(1)
  expect_gt(ref, 0)
  expect_lt(ref, 0.2)
  for (a in 2^c(-16, 16)) expect_identical(fit(a), ref, num.eq = FALSE)
})

test_that("one informative predictor gives the analytic variance even with a null column", {
  for (a in c(1e-8, 1e-4, 1, 100, 1e4)) {
    b <- a * c(1, 0)
    s <- a^2 * c(0.01, Inf)
    for (method in c("optim", "uniroot")) {
      V <- optimize_gaussian_prior_variance(b, s, c(.5, .5), 0, method)
      expect_lte(abs(V / a^2 - (1 - 0.01)), .Machine$double.eps)
    }
  }
})

test_that("changing response units preserves Gaussian and SuSiE-inf fits", {
  set.seed(1)
  n <- 500
  X <- matrix(as.numeric(rbinom(n * 50, 2, 0.3)), n, 50)
  y <- drop(X[, c(5, 40)] %*% c(0.4, -0.35) + rnorm(n))
  Xc <- scale(X, scale = FALSE)
  yc <- y - mean(y)
  fits <- function(a, method) suppressMessages(list(
    susie(X, a * y, L = 5, unmappable_effects = method),
    susie_ss(crossprod(Xc), drop(crossprod(Xc, yc)) * a, sum(yc^2) * a^2,
             n, L = 5, unmappable_effects = method, check_prior = TRUE)
  ))
  for (method in c("none", "inf")) {
    ref <- fits(1, method)
    # Binary scaling is exact, so no optimizer tolerance is needed.
    for (a in 2^c(-16, 16)) {
      fit <- fits(a, method)
      for (i in seq_along(fit)) {
        f <- fit[[i]]
        r <- ref[[i]]
        expect_true(all(f$pip[c(5, 40)] > 0.95))
        expect_identical(f$pip, r$pip)
        expect_identical(f$alpha, r$alpha)
        expect_identical(f$sets$cs, r$sets$cs)
        expect_identical(f$V / a^2, r$V)
        expect_identical(f$sigma2 / a^2, r$sigma2)
        expect_identical(susie_get_posterior_mean(f) / a, susie_get_posterior_mean(r))
        expect_identical(susie_get_posterior_sd(f) / a, susie_get_posterior_sd(r))
      }
    }
  }
})

# ---- uniroot method via single_effect_regression (integration) ----

test_that("single_effect_regression with estimate_prior_method='uniroot' gives valid output", {
  set.seed(2001)
  setup <- setup_individual_data(n = 100, p = 30, L = 3)
  setup$params$estimate_prior_method <- "uniroot"
  l <- 1
  setup$model <- compute_residuals.individual(setup$data, setup$params, setup$model, l)

  result <- single_effect_regression(setup$data, setup$params, setup$model, l)

  expect_gte(result$V[l], 0)
  expect_true(is.finite(result$V[l]))
  expect_equal(sum(result$alpha[l, ]), 1, tolerance = 1e-10)
})

test_that("single_effect_regression uniroot estimates positive V for strong signal", {
  set.seed(2002)
  n <- 100; p <- 30
  base_data <- generate_base_data(n, p, k = 1, signal_sd = 10, seed = NULL)
  X <- set_X_attributes(base_data$X, center = TRUE, scale = TRUE)
  y <- base_data$y - mean(base_data$y)
  data   <- structure(list(X = X, y = y, n = n, p = p, mean_y = mean(base_data$y)),
                      class = "individual")
  params <- create_base_params(L = 1, p = p, additional_params = list(
    estimate_prior_method = "uniroot", use_NIG = FALSE, check_null_threshold = 0.1))
  model  <- create_base_model(L = 1, p = p, n = n, X_attr = attr(X, "d"))
  model  <- compute_residuals.individual(data, params, model, 1)

  result <- single_effect_regression(data, params, model, 1)

  expect_gt(result$V, 0)
  expect_true(is.finite(result$V))
})
