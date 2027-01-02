context("Refinement unit tests")

# ---- Basic properties ----

test_that("run_refine returns a valid susie model with correct structure and probability constraints", {
  setup <- create_model_with_cs(seed = 100)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found in initial model")

  refined <- run_refine(setup$model, setup$data, setup$params)

  # Required fields present
  expect_true("alpha" %in% names(refined))
  expect_true("mu"    %in% names(refined))
  expect_true("V"     %in% names(refined))
  expect_true("sigma2" %in% names(refined))
  expect_true("elbo"  %in% names(refined))

  # Dimensions preserved
  expect_equal(nrow(refined$alpha), nrow(setup$model$alpha))
  expect_equal(ncol(refined$alpha), ncol(setup$model$alpha))
  expect_equal(nrow(refined$mu),    nrow(setup$model$mu))
  expect_equal(ncol(refined$mu),    ncol(setup$model$mu))

  # Valid probability distributions
  expect_true(all(refined$alpha >= 0))
  expect_true(all(refined$alpha <= 1))
  row_sums <- rowSums(refined$alpha)
  expect_true(all(abs(row_sums - 1) < 1e-10))

  # Finite ELBO
  expect_true(all(is.finite(refined$elbo)))
  expect_true(is.finite(susie_get_objective(refined)))
})

test_that("run_refine maintains or improves ELBO", {
  setup <- create_model_with_cs(seed = 101)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found in initial model")

  initial_elbo <- susie_get_objective(setup$model)
  refined <- run_refine(setup$model, setup$data, setup$params)

  expect_gte(susie_get_objective(refined), initial_elbo - 1e-6)
})

# ---- Convergence behavior ----

test_that("run_refine convergence is deterministic", {
  setup <- create_model_with_cs(seed = 112)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found in initial model")

  refined1 <- run_refine(setup$model, setup$data, setup$params)
  refined2 <- run_refine(setup$model, setup$data, setup$params)

  expect_equal(susie_get_objective(refined1), susie_get_objective(refined2),
               tolerance = 1e-8)
})

test_that("run_refine ELBO is monotonically non-decreasing within a run", {
  setup <- create_model_with_cs(seed = 131)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  refined <- run_refine(setup$model, setup$data, setup$params)

  elbo_diff <- diff(refined$elbo)
  expect_true(all(elbo_diff > -1e-6))
})

# ---- Edge cases ----

test_that("run_refine with no credible sets returns model unchanged", {
  set.seed(113)
  n <- 100; p <- 50
  X <- matrix(rnorm(n * p), n, p)
  y <- rnorm(n)

  model <- suppressWarnings(susie(X, y, L = 5, verbose = FALSE))

  constructor_result <- individual_data_constructor(
    X = X, y = y, L = 5,
    standardize = TRUE, intercept = TRUE,
    estimate_residual_method = "MLE",
    convergence_method = "elbo",
    coverage = 0.95, min_abs_corr = 0.5,
    n_purity = 100,
    track_fit = FALSE
  )

  # If susie happens to find CS with this pure-noise data, re-seed to guarantee no CS
  if (!is.null(model$sets) && length(model$sets$cs) > 0) {
    set.seed(9999)
    X2 <- matrix(rnorm(n * p), n, p)
    y2 <- rnorm(n)
    model <- suppressWarnings(susie(X2, y2, L = 5, verbose = FALSE))
    constructor_result <- individual_data_constructor(
      X = X2, y = y2, L = 5,
      standardize = TRUE, intercept = TRUE,
      estimate_residual_method = "MLE",
      convergence_method = "elbo",
      coverage = 0.95, min_abs_corr = 0.5,
      n_purity = 100,
      track_fit = FALSE
    )
  }

  skip_if(!is.null(model$sets) && length(model$sets$cs) > 0,
          "Could not produce a no-CS model")

  initial_elbo <- susie_get_objective(model)
  refined <- run_refine(model, constructor_result$data, constructor_result$params)

  expect_equal(susie_get_objective(refined), initial_elbo, tolerance = 1e-8)
})

test_that("run_refine with single credible set maintains or improves ELBO", {
  setup <- create_model_with_cs(n = 200, p = 100, L = 10, n_causal = 1, seed = 114)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  initial_elbo <- susie_get_objective(setup$model)
  refined <- run_refine(setup$model, setup$data, setup$params)

  expect_true(is.finite(susie_get_objective(refined)))
  expect_gte(susie_get_objective(refined), initial_elbo - 1e-6)
})

# ---- Parameter handling ----

test_that("run_refine with verbose=TRUE prints Block ascent progress messages", {
  setup <- create_model_with_cs(seed = 118)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  params_verbose <- setup$params
  params_verbose$verbose <- TRUE

  expect_message(
    run_refine(setup$model, setup$data, params_verbose),
    "Block ascent iter"
  )
})

test_that("run_refine with verbose=FALSE produces no output", {
  setup <- create_model_with_cs(seed = 119)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  params_silent <- setup$params
  params_silent$verbose <- FALSE

  expect_silent(run_refine(setup$model, setup$data, params_silent))
})

test_that("run_refine emits hint message when model_init is supplied", {
  setup <- create_model_with_cs(seed = 120)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  params_with_init <- setup$params
  params_with_init$model_init <- list(alpha = setup$model$alpha)

  expect_message(
    run_refine(setup$model, setup$data, params_with_init),
    "model_init is not used"
  )
})

test_that("run_refine preserves null_weight unchanged", {
  setup <- create_model_with_cs(seed = 122)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  initial_null_weight <- setup$model$null_weight
  refined <- run_refine(setup$model, setup$data, setup$params)

  expect_equal(refined$null_weight, initial_null_weight)
})

# ---- Mathematical properties ----

test_that("run_refine maintains valid prior variances, residual variance, prior weights, and KL", {
  setup <- create_model_with_cs(seed = 128)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  refined <- run_refine(setup$model, setup$data, setup$params)

  # Prior variances non-negative and finite
  expect_true(all(refined$V >= 0))
  expect_true(all(is.finite(refined$V)))

  # Residual variance positive and finite
  expect_gt(refined$sigma2, 0)
  expect_true(is.finite(refined$sigma2))

  # Prior weights valid distribution
  expect_equal(length(refined$pi), length(setup$model$pi))
  expect_true(all(refined$pi >= 0))
  expect_lt(abs(sum(refined$pi) - 1), 1e-10)

  # KL non-negative (within numerical tolerance)
  expect_true(all(refined$KL >= -1e-6))
})

# ---- Integration ----

test_that("run_refine works with individual data and output is compatible with susie_get functions", {
  setup <- create_model_with_cs(seed = 123)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  expect_equal(class(setup$data), "individual")
  refined <- run_refine(setup$model, setup$data, setup$params)

  # PIPs valid
  pips <- susie_get_pip(refined)
  expect_equal(length(pips), ncol(refined$alpha))
  expect_true(all(pips >= 0 & pips <= 1))

  # CS is NULL or list
  cs <- susie_get_cs(refined)
  expect_true(is.null(cs) || is.list(cs))

  # Posterior mean finite
  expect_true(all(is.finite(susie_get_posterior_mean(refined))))

  # Fitted values present, correct length, finite
  expect_true("fitted" %in% names(refined))
  expect_equal(length(refined$fitted), nrow(setup$X))
  expect_true(all(is.finite(refined$fitted)))

  # Intercept present and finite
  expect_true("intercept" %in% names(refined))
  expect_true(is.finite(refined$intercept))
})

test_that("run_refine works with sufficient statistics data", {
  set.seed(124)
  n <- 100; p <- 50
  X <- matrix(rnorm(n * p), n, p)
  X <- scale(X)
  beta <- rep(0, p)
  beta[c(5, 15, 25)] <- c(1.5, -1.2, 1.0)
  y <- as.vector(X %*% beta + rnorm(n, sd = 0.5))

  XtX <- crossprod(X)
  Xty <- as.vector(crossprod(X, y))
  yty <- sum(y^2)

  model <- susie_ss(XtX, Xty, yty, n = n, L = 5, verbose = FALSE)
  skip_if(is.null(model$sets) || length(model$sets$cs) == 0,
          "No credible sets found")

  constructor_result <- sufficient_stats_constructor(
    XtX = XtX, Xty = Xty, yty = yty, n = n, L = 5,
    standardize = TRUE,
    estimate_residual_method = "MLE",
    convergence_method = "elbo",
    coverage = 0.95, min_abs_corr = 0.5,
    n_purity = 100,
    track_fit = FALSE
  )

  refined <- run_refine(model, constructor_result$data, constructor_result$params)

  expect_true(is.finite(susie_get_objective(refined)))
  expect_gte(susie_get_objective(refined), susie_get_objective(model) - 1e-6)
})

# ---- Signal recovery ----

test_that("run_refine maintains valid PIPs and recovers causal signal", {
  setup <- create_model_with_cs(n = 200, p = 100, L = 10, n_causal = 3, seed = 132)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  refined <- run_refine(setup$model, setup$data, setup$params)
  pips <- susie_get_pip(refined)

  expect_equal(length(pips), ncol(refined$alpha))
  expect_true(all(pips >= 0 & pips <= 1))

  # At least one of the top-5 PIPs overlaps with a true causal variable
  top_vars <- order(pips, decreasing = TRUE)[1:5]
  expect_gte(length(intersect(top_vars, setup$causal_idx)), 1L)

  # Null variables have low median PIP
  null_pips <- pips[setdiff(seq_along(pips), setup$causal_idx)]
  expect_lt(median(null_pips), 0.3)
})

# ---- Stress testing ----

test_that("run_refine handles varied dimensions: large L, large p, multiple signals", {
  configs <- list(
    list(n = 150, p = 80,  L = 20, n_causal = 4, seed = 138),
    list(n = 150, p = 200, L = 10, n_causal = 3, seed = 139),
    list(n = 200, p = 100, L = 10, n_causal = 5, seed = 137)
  )

  for (cfg in configs) {
    setup <- create_model_with_cs(n = cfg$n, p = cfg$p, L = cfg$L,
                                  n_causal = cfg$n_causal, seed = cfg$seed)
    skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
            "No credible sets found")

    params_loose <- setup$params
    params_loose$tol <- 1e-3

    refined <- run_refine(setup$model, setup$data, params_loose)

    expect_equal(nrow(refined$alpha), nrow(setup$model$alpha))
    expect_equal(ncol(refined$alpha), ncol(setup$model$alpha))
    expect_true(is.finite(susie_get_objective(refined)))
    expect_gte(susie_get_objective(refined), susie_get_objective(setup$model) - 1e-6)
  }
})

# ---- block_coordinate_ascent direct tests ----

test_that("block_coordinate_ascent returns converged=TRUE when step_fn signals converged", {
  setup <- create_model_with_cs(seed = 140)

  done_step <- function(model, data, iter)
    list(model = model, converged = TRUE)

  result <- block_coordinate_ascent(setup$model, setup$data, done_step,
                                    max_iter = 5, tol = 1e-3, verbose = FALSE)

  expect_true(result$converged)
})

test_that("block_coordinate_ascent reverts to previous model when ELBO decreases", {
  setup <- create_model_with_cs(seed = 141)
  orig_elbo <- susie_get_objective(setup$model)

  worse_step <- function(model, data, iter) {
    bad <- model
    bad$elbo <- c(bad$elbo, susie_get_objective(model) - 5)
    list(model = bad)
  }

  result <- suppressWarnings(
    block_coordinate_ascent(setup$model, setup$data, worse_step,
                            max_iter = 5, tol = 1e-3, verbose = FALSE)
  )

  expect_true(result$converged)
  expect_equal(susie_get_objective(result), orig_elbo, tolerance = 1e-8)
})

test_that("block_coordinate_ascent prints revert message when verbose and ELBO decreases", {
  setup <- create_model_with_cs(seed = 142)

  worse_step <- function(model, data, iter) {
    bad <- model
    bad$elbo <- c(bad$elbo, susie_get_objective(model) - 5)
    list(model = bad)
  }

  expect_message(
    suppressWarnings(
      block_coordinate_ascent(setup$model, setup$data, worse_step,
                              max_iter = 5, tol = 1e-3, verbose = TRUE)
    ),
    "did not improve ELBO"
  )
})

test_that("block_coordinate_ascent converges when ELBO change falls below tolerance", {
  setup <- create_model_with_cs(seed = 143)

  noop_step <- function(model, data, iter)
    list(model = model)

  result <- block_coordinate_ascent(setup$model, setup$data, noop_step,
                                    max_iter = 5, tol = 1e-3, verbose = FALSE)

  expect_true(result$converged)
})

test_that("block_coordinate_ascent prints log_msg in verbose mode", {
  setup <- create_model_with_cs(seed = 144)

  step_fn <- function(model, data, iter) {
    out <- model
    out$elbo <- c(out$elbo, susie_get_objective(model) + 1e-6)
    list(model = out, converged = TRUE, log_msg = "custom-log")
  }

  expect_message(
    block_coordinate_ascent(setup$model, setup$data, step_fn,
                            max_iter = 5, tol = 1e-3, verbose = TRUE),
    "custom-log"
  )
})

test_that("block_coordinate_ascent emits did-not-converge message when max_iter exhausted", {
  setup <- create_model_with_cs(seed = 145)

  improving_step <- function(model, data, iter) {
    out <- model
    out$elbo <- c(out$elbo, susie_get_objective(model) + 10)
    list(model = out, converged = FALSE)
  }

  expect_message(
    result <- block_coordinate_ascent(setup$model, setup$data, improving_step,
                                      max_iter = 3, tol = 1e-12, verbose = FALSE),
    "did not converge"
  )
  expect_false(result$converged)
})

test_that("block_coordinate_ascent accepts and forwards updated data from step_fn", {
  setup <- create_model_with_cs(seed = 146)

  step_fn <- function(model, data, iter) {
    out <- model
    out$elbo <- c(out$elbo, susie_get_objective(model))
    list(model = out, data = data)
  }

  result <- block_coordinate_ascent(setup$model, setup$data, step_fn,
                                    max_iter = 5, tol = 1e-3, verbose = FALSE)

  expect_true(result$converged)
})

# ---- Candidate generation and acceptance ----

test_that("run_refine accepts best candidate when multiple signals allow ELBO improvement", {
  setup <- create_model_with_cs(n = 300, p = 150, L = 12, n_causal = 5, seed = 147)
  skip_if(is.null(setup$model$sets) || length(setup$model$sets$cs) == 0,
          "No credible sets found")

  refined <- run_refine(setup$model, setup$data, setup$params)

  expect_gte(susie_get_objective(refined), susie_get_objective(setup$model) - 1e-6)
  expect_true(is.finite(susie_get_objective(refined)))
  expect_equal(dim(refined$alpha), dim(setup$model$alpha))
})

test_that("run_refine handles all-zero pw_cs (break) and empty candidates (short-circuit) branches", {
  set.seed(148)
  n <- 100; p <- 10
  X <- matrix(rnorm(n * p), n, p)
  b <- rep(3, p)
  y <- as.vector(X %*% b + rnorm(n, sd = 0.1))

  pw <- rep(0, p)
  pw[1] <- 1

  fit <- suppressWarnings(suppressMessages(
    susie(X, y, L = 3, prior_weights = pw, refine = TRUE,
          max_iter = 10, verbose = FALSE)
  ))

  expect_s3_class(fit, "susie")
  expect_gt(fit$sigma2, 0)
})

test_that("run_refine accepts a strictly higher-ELBO candidate when the greedy fit is trapped", {
  # A decoy predictor correlated with the sum of the two causal variables traps
  # greedy IBSS in a worse local optimum; refinement escapes it, so refine = TRUE
  # ends at a STRICTLY higher ELBO than refine = FALSE (the accept-candidate path).
  set.seed(11)
  n  <- 200
  s1 <- rnorm(n); s2 <- rnorm(n)
  decoy <- 0.7 * s1 + 0.7 * s2 + rnorm(n) * 0.25
  X <- scale(cbind(s1, s2, decoy, matrix(rnorm(n * 2), n, 2)))
  y <- as.vector(1.6 * s1 + 1.6 * s2 + rnorm(n))

  fit_norefine <- suppressWarnings(susie(X, y, L = 3, refine = FALSE, verbose = FALSE))
  fit_refine   <- suppressWarnings(susie(X, y, L = 3, refine = TRUE,  verbose = FALSE))

  expect_s3_class(fit_refine, "susie")
  expect_gt(fit_norefine$pip["decoy"], 0.95)
  expect_lt(fit_refine$pip["decoy"], 0.05)
  expect_gt(susie_get_objective(fit_refine),
            susie_get_objective(fit_norefine) + 1e-6)
})

test_that("TER can split a single fitted effect without forcing a second one", {
  # SNP 3 tags the sum of SNPs 1 and 2 and has the largest marginal score.
  R <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  fit <- function(b, refine) {
    susie_rss(z = drop(R %*% b), R = R, n = 1e5, z_method = "score",
              R_finite = FALSE, L = 1, refine = refine)
  }
  one <- fit(c(12, 11, 0), FALSE)
  two <- fit(c(12, 11, 0), "ter")
  expect_equal(one$sets$cs[[1]], 3)
  expect_length(two$sets$cs, 2)
  expect_equal(sort(unlist(two$sets$cs, use.names = FALSE)), 1:2)
  expect_gt(susie_get_objective(two), susie_get_objective(one))
  expect_equal(fit(c(0, 0, 20), "ter")$alpha, fit(c(0, 0, 20), FALSE)$alpha)
})

test_that("TER retains a paired posterior with EM and an excluded predictor", {
  R <- diag(4)
  R[1:3, 1:3] <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  fit <- function(init = NULL) {
    susie_rss(z = drop(R %*% c(12, 11, 0, 0)), R = R, n = 1e5,
              z_method = "score", R_finite = FALSE, prior_weights = c(1, 1, 1, 0),
              L = if (is.null(init)) 1 else 2, model_init = init,
              estimate_prior_method = "EM", refine = "ter")
  }
  f <- fit()
  expect_setequal(unlist(f$sets$cs, use.names = FALSE), 1:2)
  expect_true(all(f$alpha[, 4] == 0))
  expect_true(all(is.finite(c(f$lbf, f$lbf_variable, susie_get_posterior_sd(f)))))
  expect_true(f$pair$rho > 0 && f$pair$rho < 1)
  expect_true(all(diff(f$elbo) >= -1e-7))
  warm <- fit(f)
  expect_equal(warm$pair$rows, f$pair$rows)
  expect_gte(susie_get_objective(warm), susie_get_objective(f) - 1e-7)
})

test_that("the paired log BF compares the pair with the partner alone", {
  # With identical predictors, the Gaussian pair posterior is exact.
  data <- structure(list(X = matrix(1, 1, 2)), class = "ss")
  m <- create_base_model(2, 2, X_attr = c(1, 1))
  m$mu[] <- 2
  m$residuals <- c(4, 4)
  m$KL[] <- NA_real_
  m$pair <- initialize_pair(data, m, 1:2)
  fit <- paired_effect_regression(data, list(), m, 1)
  expected <- dnorm(6, sd = sqrt(3), log = TRUE) - dnorm(6, sd = sqrt(2), log = TRUE)
  expect_equal(fit$lbf[1], expected)
  expect_equal(fit$lbf_variable[1, ], rep(expected, 2))
})

test_that("TER initializes the covariance at the two selected positions", {
  x <- setup_ss_data(p = 3, L = 2)
  m <- x$model
  m$alpha[2, ] <- c(1, 0, 0)
  m$V <- c(.2, .5)
  pair <- initialize_pair(x$data, m, 1:2, alpha_a = c(0, 0, 1))
  u <- c(pair$u[1, 3], pair$u[2, 1])
  G <- x$data$XtX[c(3, 1), c(3, 1)]
  S <- solve(G / m$sigma2 + diag(1 / m$V))
  expect_equal(unname(u^2), diag(S))
  expect_equal(pair$rho * prod(u), S[1, 2])
})

test_that("TER gives the same split from individual data and summary statistics", {
  set.seed(14)
  n <- 400
  x <- matrix(rnorm(2 * n), n)
  # Place the two causal variants in different panels with a partial last tile.
  X <- cbind(x[, 1], 0.7 * rowSums(x) + rnorm(n, sd = 0.35),
             matrix(rnorm(254 * n), n), x[, 2])
  y <- drop(scale(1.6 * rowSums(x) + rnorm(n)))
  ss <- compute_suff_stat(X, y, standardize = TRUE)
  fit <- function(fun, ...) fun(..., L = 1, refine = "ter",
                                estimate_residual_variance = FALSE)
  raw <- fit(susie, X, y)
  suff <- fit(susie_ss, ss$XtX, ss$Xty, ss$yty, n)
  rss <- fit(susie_rss, z = ss$Xty / sqrt(n - 1), R = cor(X),
             n = n, z_method = "score", R_finite = FALSE)
  expect_length(raw$sets$cs, 2)
  factor <- fit(susie_rss, z = ss$Xty / sqrt(n - 1), X = X,
                n = n, z_method = "score", R_finite = FALSE)
  sparse <- fit(susie, Matrix::Matrix(X, sparse = TRUE), y)
  expect_setequal(unlist(raw$sets$cs, use.names = FALSE), c(1, ncol(X)))
  for (other in list(suff, rss, factor, sparse)) {
    expect_equal(unname(other$alpha), unname(raw$alpha))
    expect_equal(unname(other$lbf_variable), unname(raw$lbf_variable))
    expect_equal(other$elbo, raw$elbo)
  }
})

test_that("TER reuses a matrix only for identical inputs", {
  d <- ter_inputs(diag(3), 1:3, 1, key = 1)$design
  hit <- ter_inputs(stop("unexpected rebuild"), 3:1, 2, d, key = 1)
  expect_identical(hit$design, d, num.eq = FALSE)
  expect_identical(hit$r, 3:1)
  expect_identical(hit$s, 2)
  next_key <- 1 + .Machine$double.eps
  miss <- ter_inputs(2 * diag(3), 3:1, 2, d, key = next_key)
  expect_identical(miss$design$G, 2 * diag(3), num.eq = FALSE)
})

test_that("TER refreshes the design when panel weights change", {
  panels <- list(diag(2), matrix(c(1, 0.5, 0.5, 1), 2))
  d <- structure(list(panel_R = panels, K = 2, nm1 = 100, Xty = 1:2),
                 class = c("ss_mixture", "ss"))
  m <- list(omega = c(0.75, 0.25), XtXr = numeric(2), sigma2 = 1)
  m$runtime <- list(ter = compute_ter_statistics(d, m)$design)
  m$omega <- rev(m$omega)
  expect_identical(compute_ter_statistics(d, m)$design$G[1, 2], 37.5, num.eq = FALSE)
})

test_that("TER refreshes the RSS-lambda design when sigma2 changes", {
  x <- setup_rss_lambda_data(seed = 31)
  m <- ibss_initialize(x$data, x$params)
  m$runtime <- list(ter = compute_ter_statistics(x$data, m)$design)
  m$sigma2 <- m$sigma2 / 2
  m <- update_derived_quantities(x$data, x$params, m)
  fresh <- m
  fresh$runtime <- NULL
  expect_identical(compute_ter_statistics(x$data, m), compute_ter_statistics(x$data, fresh),
                   num.eq = FALSE)
})

test_that("TER residual scores follow the current fit", {
  x <- setup_individual_data()
  m <- compute_residuals(x$data, x$params, x$model, 1)
  for (shift in c(0, 0.1)) {
    m$Xr <- m$Xr + shift
    expect_identical(compute_ter_statistics(x$data, m)$r,
                     compute_Xty(x$data$X, x$data$y - m$Xr), num.eq = FALSE)
  }
})

test_that("TER tile bounds match direct normalization across panels", {
  set.seed(21)
  p <- 257L
  G <- crossprod(matrix(rnorm(37 * p), 37))
  r <- rnorm(p)
  d <- ter_inputs(G, r, 1)$design
  search <- function(x) ter_search_cpp(x, r, matrix(0, p, 2), matrix(0, 2, 2),
                                        numeric(p), 1, 0L)
  q <- search(d)
  rho <- G / outer(d$norm, d$norm)
  tiles <- split(seq_len(p), ceiling(seq_len(p) / 16))
  bounds <- unlist(lapply(seq_along(tiles), function(j)
    vapply(seq_len(j - 1L), function(i) max(abs(rho[tiles[[i]], tiles[[j]]])), 0)))
  expect_identical(q$bounds, bounds, num.eq = FALSE)
  d$bounds <- q$bounds
  expect_identical(search(d), q, num.eq = FALSE)
})

test_that("TER respects numerical rank and column scaling", {
  search <- function(design, r)
    ter_search_cpp(design, r, matrix(0, 2, 2), matrix(0, 2, 2), c(0, 0), 1, 0L)

  set.seed(1)
  x <- rnorm(61)
  raw <- function(x, y) {
    X <- suppressMessages(susie(cbind(x, y), x, L = 1, init_only = TRUE))$data$X
    ter_inputs(NULL, c(1, 1), 1, X = X, center = colMeans(X))$design
  }
  for (sign in c(1, -1))
    expect_length(search(raw(x, sign*x), c(1, sign)), 0)

  # Distinct columns within rounding distance of a rank-one cross-product.
  x <- rnorm(10000)
  near <- raw(x, x + 1e-6 * rnorm(length(x)))
  expect_true(is.finite(search(near, c(1, -1))$beta))
  for (s in c(1e-200, 1e200)) {
    G <- s * matrix(c(1, .9, .9, 1), 2)
    r <- sqrt(s) * c(2, -1)
    design <- ter_inputs(G, r, 1)$design
    expect_equal(search(design, r)$beta * sqrt(s), -2.8/.19)
    expect_identical(search(design, rev(r))$i, 2L)
  }
})

test_that("a zero-prior variable cannot change the TER proposal", {
  F <- matrix(c(-3, -3, 0, 2, -2, 4, -1, -2, 1), 3)
  proposal <- function(z) {
    r <- c(2, 3, z)
    ter_search_cpp(ter_inputs(diag(3), r, 1)$design, r, F, matrix(0, 3, 3),
                   c(0, 0, -Inf), 1, 3L)
  }
  expect_identical(proposal(0), proposal(1000))
})

test_that("TER checks the objective and design before searching", {
  y <- sin(1:40)
  expect_error(susie_rss(z = c(1, 2), R = diag(2), n = 100, refine = "ter",
                         slot_prior = slot_prior_betabinom(1, 1)), "slot_prior")
  expect_error(susie_trendfilter(y, L = 1, use_mad = FALSE, refine = "ter"),
               "explicit design")
})

test_that("TER rejects unstable restarts without discarding a valid fit", {
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- 0.99999989183
  fit <- function(B, refine) susie_rss(
    z = c(.07, -.07, 8), R = R, n = 97173, L = 2, z_method = "score",
    R_finite = B, convergence_method = "pip", refine = refine, track_fit = TRUE)
  for (B in list(NULL, 500)) {
    base <- fit(B, FALSE)
    trial <- fit(B, "ter")
    expect_equal(trial$ter, list(accepted = 0L, reason = "check_prior"))
    trial$ter <- NULL
    expect_identical(trial, base)
  }
})

test_that("TER commits only after the new fit converges", {
  R <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3,
              dimnames = list(letters[1:3], letters[1:3]))
  run <- function(...) susie_rss(z = drop(R %*% c(12, 11, 0)), R = R,
    n = 1e5, L = 1, z_method = "score", track_fit = TRUE, ...)
  base <- run()
  limited <- run(max_iter = base$niter, refine = "ter")
  expect_identical(limited$ter$reason, "max_iter")
  limited$ter <- NULL
  expect_identical(limited, base)
  fit <- run(R_finite = 2000, R_mismatch = "eb_mix", refine = "ter",
             convergence_method = "pip")
  expect_equal(fit$ter$accepted, 1)
  expect_true(fit$pair$rho > 0 && fit$pair$rho < 1)
  expect_equal(sweep(exp(fit$lbf_variable - fit$lbf), 2, fit$pi, "*"), fit$alpha)
  expect_equal(fit$V, rowSums(fit$alpha * fit$mu2), tolerance = 1e-12)
  expect_identical(names(fit$pip), letters[1:3])
  expect_equal(sort(unlist(fit$sets$cs, use.names = FALSE)), 1:2)
  expect_false(fit$R_finite_diagnostics$SER_fallback)
  d <- fit$R_finite_diagnostics
  expect_identical(names(d$bf_attenuation$cs_max), names(fit$sets$cs))
  expect_equal(fit$trace$cs_sensitivity$cs_max_bf_attenuation,
               unname(d$bf_attenuation$cs_max))
  expect_true(max(d$bf_attenuation$cs_max) > 5)

  strict <- function(refine) run(R_finite = 2000, R_mismatch = "eb_mix",
    refine = refine, convergence_method = "pip",
    control = susie_rss_control(sensitivity_threshold = 5))
  rejected <- strict("ter")
  expect_equal(rejected$ter, list(accepted = 0L, reason = "reliability"))
  rejected$ter <- NULL
  expect_identical(rejected, strict(FALSE))

  trimmed <- run(R_finite = 2000, refine = "ter", convergence_method = "pip",
                 prior_tol = 0.0014)
  expect_equal(trimmed$sets$cs_index, which(trimmed$V > 0))

  R[3, 1:2] <- R[1:2, 3] <- .8944
  fit <- run(R_finite = 2000, R_mismatch = "eb_mix", refine = "ter",
             convergence_method = "pip", null_weight = .1)
  expect_true(is.finite(fit$R_finite_diagnostics$Q_art))
})

test_that("rRSS completes greedy fitting before TER and keeps accepted updates", {
  m <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  fit <- susie_rss(z = drop(m %*% c(12, 11, 0)), R = m, n = 1e5, L = 2,
    L_greedy = 1, R_finite = 2000, z_method = "score", convergence_method = "pip",
    refine = "ter")
  expect_equal(fit$ter$accepted, 1L)

  R <- kronecker(diag(2), m)
  run <- function(k) susie_rss(z = drop(R %*% c(12, 11, 0, 10, 9, 0)), R = R,
    n = 1e5, L = 4, R_finite = 1e4, z_method = "score", convergence_method = "pip",
    refine = "ter", max_iter = k, track_fit = TRUE)
  first <- run(5)
  expect_identical(first$ter, list(accepted = 1L, reason = "max_iter"))
  expect_identical(run(6), first)
  expect_equal(run(100)$ter$accepted, 2L)
})

test_that("rRSS uses the same projected objective for a sketch and its LD", {
  set.seed(317)
  X <- matrix(rnorm(60), 6, 10)
  R <- cor(X)
  z <- drop(R %*% rnorm(10))
  build <- function(...) {
    a <- susie_rss(z = z, n = 600, R_finite = 6, L = 1, init_only = TRUE,
                   z_method = "score", convergence_method = "pip", ...)
    f <- susie_workhorse(a$data, a$params)
    f$mu[] <- .07
    b <- rss_ter_design(a$data, f)
    list(G = crossprod(b$X), h = b$Xty)
  }
  expect_equal(build(X = X), build(R = R), tolerance = 1e-8)
})

test_that("TER whitening gives the joint score and precision under population mismatch", {
  C <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  z <- c(4, 3, 2)
  a <- susie_rss(z = z, R = C, n = 501, L = 1, R_mismatch = "eb",
                 z_method = "score", convergence_method = "pip", init_only = TRUE)
  f <- susie_workhorse(a$data, a$params)
  f$sigma2 <- 0.8
  f$R_finite_diagnostics$lambda_bias <- 0.03
  f$mu[] <- 0.1
  b <- sqrt(500) * get_total_effect(f)
  eta <- C %*% b
  H <- sum(b * eta) * C + tcrossprod(eta)
  D <- rss_ter_design(a$data, f)
  P <- solve(C + 0.03 * H / f$sigma2)
  expect_equal(crossprod(D$X) / 500, C %*% P %*% C)
  expect_equal(D$Xty / sqrt(500), drop(C %*% P %*% z))
})

test_that("TER leaves panel weight estimation to the initial fit", {
  R <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  run <- function(refine) susie_rss(
    z = drop(R %*% c(12, 11, 0)), R = list(R, diag(3)), n = 1e5,
    z_method = "score", L = 1, R_finite = 5000, refine = refine,
    convergence_method = "pip")
  base <- run(FALSE)
  fit <- run("ter")
  expect_identical(fit$omega_weights, base$omega_weights)
  expect_identical(fit$single_panel_fits, base$single_panel_fits)
})

test_that("TER uses the projected covariance of the normalized reference and population error", {
  C <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  z <- c(5.5, 3, 2)
  B <- 80
  a <- susie_rss(z = z, R = C, n = 501, L = 1, R_finite = B,
                 R_mismatch = "eb_mix", z_method = "score",
                 convergence_method = "pip", init_only = TRUE)
  f <- susie_workhorse(a$data, a$params)
  f$sigma2 <- 0.8
  f$mu[] <- 0.1
  m <- sqrt(500) * get_total_effect(f)
  eta <- drop(C %*% m)
  H <- sum(m * eta) * C + tcrossprod(eta)
  # Direct delta method for the sample correlation, before whitening.
  A <- diag(eta) + C %*% diag(m)
  D <- C %*% diag(eta) %*% t(A)
  finite <- (H - D - t(D) + A %*% (C^2) %*% t(A) / 2) / (B - 1)
  for (lambda in c(0, .03)) {
    f$R_finite_diagnostics$lambda_bias <- lambda
    w <- compute_mixture_gate(sqrt(500) * (z - eta), eta^2, B, lambda,
                              f$sigma2, a$data, a$data$z_marginal, a$data$eb_mix_z_ref)
    if (lambda > 0) expect_gt(diff(range(w)), .01)
    delta <- finite + lambda * H * tcrossprod(sqrt(w))
    P <- solve(C + delta / f$sigma2)
    b <- rss_ter_design(a$data, f)
    expect_equal(crossprod(b$X) / 500, C %*% P %*% C)
    expect_equal(b$Xty / sqrt(500), drop(C %*% P %*% z))
  }
})

test_that("TER with unit mixture weights reduces to the regional correction", {
  C <- matrix(c(1, .6, .88, .6, 1, .88, .88, .88, 1), 3)
  z <- 14 * C[, 1]
  for (B in list(NULL, 80)) {
    a <- susie_rss(z = z, R = C, n = 501, L = 1, R_finite = B,
                   R_mismatch = "eb_mix", z_method = "score",
                   convergence_method = "pip", init_only = TRUE)
    f <- susie_workhorse(a$data, a$params)
    f$R_finite_diagnostics$lambda_bias <- .03
    m <- sqrt(500) * get_total_effect(f)
    eta <- drop(C %*% m)
    w <- compute_mixture_gate(sqrt(500) * (z - eta), eta^2, a$data$R_finite_B,
                              .03, f$sigma2, a$data, a$data$z_marginal, a$data$eb_mix_z_ref)
    expect_true(all(w == 1))
    b <- rss_ter_design(a$data, f)
    a$data$R_mismatch <- "eb"
    g <- rss_ter_design(a$data, f)
    expect_equal(crossprod(b$X), crossprod(g$X))
    expect_equal(b$Xty, g$Xty)
  }
})
