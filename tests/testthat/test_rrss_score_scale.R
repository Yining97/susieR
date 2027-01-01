test_that("rRSS depends on standardized scores when predictor units change", {
  R <- 0.3^abs(outer(1:5, 1:5, "-"))
  z <- c(5, 2, 1, 0, -2)
  se <- c(.04, .20, .06, .125, .07)
  run <- function(standardize) {
    obj <- suppressMessages(susie_rss(
      bhat = z * se, shat = se, R = R, n = 101, var_y = 1, init_only = TRUE,
      standardize = standardize, R_finite = 100, R_mismatch = "eb_mix"))
    data <- obj$data
    s <- sqrt(diag(data$XtX))
    b <- c(3, 0, 0, -2, 0) / s
    g <- drop(data$XtX %*% b)
    m <- list(alpha = matrix(rep(.2, 5), 1), mu = matrix(5 * b, 1),
              sigma2 = 1, lambda_bias = 0, XtXr = g,
              R_finite_diagnostics = list(lambda_bias = .04))
    finite <- compute_shat2_inflation(data, m, g, b, data$Xty - g)$infl
    expect_equal(finite, 1 + (sum(b * g) + (g / s)^2) / 100)
    m$lambda_bias <- .04
    gate <- compute_shat2_inflation(data, m, g, b, data$Xty - g)$infl
    state <- compute_R_mismatch_state(data, obj$params, m)
    alpha <- c(.55, .45, 0, 0, 0)
    coherence <- compute_ser_ld_coherence(data, m, alpha)
    expect_equal(coherence, sum(outer(alpha, alpha) * R^2))
    ter <- rss_ter_design(data, m)
    list(infl = gate, lambda = state$lambda_bias,
         gram = crossprod(ter$X) / outer(s, s), score = ter$Xty / s)
  }
  expect_equal(run(FALSE), run(TRUE), tolerance = 1e-7)
})

test_that("an effect with no remaining inflation cannot retain an old BF loss", {
  m <- list(alpha = matrix(c(.99, .01), 1), sets = list(cs = list(L1 = 1),
            cs_index = 1L), R_finite_diagnostics = list())
  update <- function(m, inflation) {
    m$shat2_inflation <- rep(inflation, 2)
    stats <- list(betahat = c(12, 0), shat2 = m$shat2_inflation)
    check_R_reliability(record_R_bf_attenuation(m, stats, V = 100, l = 1), list())
  }
  m <- update(m, 100)
  expect_true(m$R_finite_diagnostics$R_reliability_flag)
  m <- update(m, 1)
  expect_equal(m$R_bf_attenuation[1, ], c(0, 0))
  expect_false(m$R_finite_diagnostics$R_reliability_flag)
})
