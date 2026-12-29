test_that("scalar Gaussian objective matches the full posterior exactly", {
  b <- c(-0.5, 0, 2, 0)
  pi <- c(0, 0.2, 0.5, 0.3)
  for (s in list(rep(0.1, 4), c(0.2, 0.3, 1, Inf))) {
    objective <- gaussian_ser_evaluator(b, s, pi)
    for (V in c(0, exp(-30), 0.1, exp(15))) {
      bf <- -0.5 * log(1 + V / s) + 0.5 * b^2 * V / (s * (V + s))
      bf[!is.finite(s)] <- 0
      ref <- apply_ser_lbf(list(pi = pi), bf, s)
      expect_identical(objective(V), ref$lbf_model, num.eq = FALSE)
    }
  }
})

test_that("prior optimization uses only exact repeats", {
  x <- setup_ss_data()
  m <- compute_residuals(x$data, x$params, x$model, 1)
  m$runtime <- list()
  s <- compute_ser_statistics(x$data, x$params, m, 1)
  optimize_V <- function(model, stats)
    optimize_prior_variance(x$data, x$params, model, stats, V_init = 0.2)
  first <- optimize_V(m, s)
  expect_identical(optimize_V(first$model, s)$V, first$V)
  s$betahat[1] <- 20
  expect_identical(optimize_V(first$model, s)$V, optimize_V(m, s)$V)
})

test_that("column screening preserves the sample variance criterion", {
  X <- cbind(0, 1:4, rep(1/3, 4), c(0, 0, 0, 1e-170), c(Inf, 1:3))
  v <- apply(X, 2, var)
  expect_identical(constant_columns(X), unname(which(v == 0 | is.na(v))))
})

test_that("cached products follow the current coefficients", {
  for (x in list(setup_individual_data(), setup_ss_data())) {
    m <- x$model
    m$runtime <- list()
    m$mu[2, ] <- seq_len(x$data$p)
    saved <- cache_effect_product(x$data, m, 2)
    expect_identical(saved$runtime$products[[2]]$value, effect_product(x$data, m, 2))
    saved$mu[2, 1] <- m$mu[2, 1] <- 3
    expect_identical(effect_product(x$data, saved, 2), effect_product(x$data, m, 2))
    score <- x$data
    score$er2 <- get_ER2(x$data, saved)
    expect_identical(Eloglik(score, saved), Eloglik(x$data, saved), num.eq = FALSE)
  }
})

test_that("SuSiE-inf projections preserve both BLAS evaluation orders", {
  set.seed(17)
  V <- matrix(rnorm(96), 12, 8)
  mu <- matrix(rnorm(36), 3)
  a <- matrix(runif(36), 3)
  omega <- matrix(rexp(36), 3)
  for (elbo in c(FALSE, TRUE)) {
    project <- function(b) if (elbo) t(V) %*% b else crossprod(V, b)
    d <- project(colSums(mu * a))^2
    tmp <- numeric(12)
    for (l in 1:3) {
      d <- d - project(mu[l, ] * a[l, ])^2
      tmp <- tmp + a[l, ] * (mu[l, ]^2 + 1 / omega[l, ])
    }
    ref <- d + rowSums(sweep(t(V^2), 2, tmp, `*`))
    m <- inf_moments(a, mu, omega, V, V^2, elbo)
    expect_identical(m$Vtb, project(colSums(mu * a)), num.eq = FALSE)
    expect_identical(m$diag, ref, num.eq = FALSE)
  }
})

test_that("SuSiE-inf scores the supplied design and accepts column priors", {
  set.seed(28)
  X <- matrix(rnorm(400), 50)
  o <- susie(X, X[, 1] + rnorm(50), L = 2, unmappable_effects = "inf",
             scaled_prior_variance = matrix(c(0.1, 0.2), 2),
             estimate_prior_variance = FALSE, init_only = TRUE)
  score <- function(m) get_objective(o$data, o$params, m)
  m <- ibss_initialize(o$data, o$params)
  ref <- score(m)
  m$predictor_weights[] <- 0
  expect_identical(score(m), ref, num.eq = FALSE)
  fit <- susie_workhorse(o$data, o$params)
  expect_true(is.finite(score(fit)))
  o$params$scaled_prior_variance <- drop(o$params$scaled_prior_variance)
  expect_identical(fit$alpha, susie_workhorse(o$data, o$params)$alpha, num.eq = FALSE)
})

test_that("NIG-EM saves the product of the updated posterior", {
  x <- setup_individual_data()
  o <- susie(x$data$X, x$data$y, L = 2, estimate_residual_method = "NIG",
             estimate_prior_method = "EM", init_only = TRUE)
  m <- ibss_initialize(o$data, o$params)
  m$runtime <- list()
  m <- single_effect_update(o$data, o$params, m, 1)
  b <- m$alpha[1, ] * m$mu[1, ]
  expect_identical(m$runtime$products[[1]]$value, compute_Xb(o$data$X, b), num.eq = FALSE)
})

test_that("RSS-lambda reuses only fixed quantities across variance candidates", {
  set.seed(25)
  R <- cor(matrix(rnorm(500), 50))
  o <- susie_rss_lambda(rnorm(10), R, n = 50, L = 2, lambda = 0.1, init_only = TRUE)
  m <- ibss_initialize(o$data, o$params)
  m <- ibss_fit(o$data, o$params, m)
  score <- rss_lambda_score(o$data, m)
  data <- o$data
  data$lambda_design <- rss_lambda_design(data, m)
  for (s in c(m$sigma2, 0.2, 0.5, 1e-4)) {
    m$sigma2 <- s
    expect_identical(score(s), Eloglik(o$data, m), num.eq = FALSE)
    expect_identical(update_derived_quantities(data, o$params, m),
                     update_derived_quantities(o$data, o$params, m), num.eq = FALSE)
  }
})

test_that("IBSS matches sequential updates with no runtime cache", {
  for (x in list(setup_individual_data(), setup_ss_data(),
                 setup_ss_data(unmappable_effects = "inf"), setup_rss_lambda_data(seed = 9))) {
    ref <- ibss_initialize(x$data, x$params)
    fit <- ref
    fit$runtime <- list()
    for (i in 1:2) {
      fit <- ibss_fit(x$data, x$params, fit)
      for (l in seq_len(nrow(ref$alpha)))
        ref <- single_effect_update(x$data, x$params, ref, l)
      expect_identical(fit[names(ref)], ref[names(ref)], num.eq = FALSE)
    }
  }
})
