#' SuSiE workhorse function
#'
#' Main orchestration for the IBSS algorithm. When `params$L_greedy`
#' is non-NULL, runs a greedy outer loop that grows `L` in linear
#' steps of `params$L_greedy` until the fit has at least one empty
#' slot (`min(lbf) < params$greedy_lbf_cutoff`, default `0.1`) or `L` reaches
#' `params$L`. With `params$L_greedy = NULL` (default), runs a
#' single fixed-`L` IBSS, output bit-identical to prior susieR.
#'
#' @param data Data object (individual, ss, or rss_lambda).
#' @param params Validated params object.
#' @return Complete fitted SuSiE model.
#'
#' @export
#' @keywords internal
susie_workhorse <- function(data, params) {
  ter <- identical(params$refine, "ter")

  if (ter && !is.null(data$R_finite_B) && inherits(data, "ss") &&
      !inherits(data, "ss_mixture"))
    return(refine_rss(data, params))

  # Fixed-lambda refits share the same initial precision matrix.
  if (identical(class(data), "rss_lambda") && !isTRUE(params$estimate_residual_variance) &&
      (!is.null(params$L_greedy) || isTRUE(params$refine)) && is.null(data$lambda_design) &&
      !is.null(params$residual_variance))
    data$lambda_design <- rss_lambda_design(data, list(sigma2 = unname(params$residual_variance)))

  # Decide before recursive fits reset L_greedy. Pair updates use the Gaussian ELBO.
  if (ter && is.null(params$pair_updates))
    params$pair_updates <- params$estimate_prior_method %in% c("optim", "uniroot", "EM") &&
      params$check_null_threshold == 0 && is.null(params$L_greedy) &&
      inherits(data, c("individual", "ss")) && !inherits(data, "ss_mixture")

  # Greedy-L outer loop. Saturation detected when any one slot's
  # lbf falls below greedy_lbf_cutoff (slot-invariant, single-round verdict).
  # Warm-start across rounds via params$model_init.
  if (!is.null(params$L_greedy)) {
    L_max   <- params$L
    L_step  <- params$L_greedy
    greedy_lbf_cutoff <- if (is.null(params$greedy_lbf_cutoff)) 0.1 else params$greedy_lbf_cutoff
    verbose <- isTRUE(params$verbose)
    history <- list()

    current_L <- min(L_step, L_max)
    fit       <- NULL
    round_n   <- 0L

    repeat {
      round_n <- round_n + 1L
      params_round          <- params
      params_round$L_greedy <- NULL                # avoid recursion
      params_round$L        <- current_L
      if (!is.null(fit)) params_round$model_init <- fit
      fit <- susie_workhorse(data, params_round)

      min_lbf <- min(fit$lbf, na.rm = TRUE)
      action  <- if (current_L >= L_max)    "L_max reached"
                 else if (min_lbf < greedy_lbf_cutoff) "saturated"
                 else                         "grow"
      history[[round_n]] <- list(L = current_L, min_lbf = min_lbf,
                                 action = action)
      if (action != "grow") break
      current_L <- min(current_L + L_step, L_max)
    }
    if (verbose) {
      message(sprintf("[L_greedy] %d round%s, greedy_lbf_cutoff=%.3f, final L=%d",
                      round_n, if (round_n == 1L) "" else "s",
                      greedy_lbf_cutoff, current_L))
      message(sprintf("%-6s %-5s %-10s %s",
                      "round", "L", "min(lbf)", "action"))
      for (i in seq_along(history)) {
        h <- history[[i]]
        message(sprintf("%-6d %-5d %-10.3f %s",
                        i, h$L, h$min_lbf, h$action))
      }
    }
    return(fit)
  }

  saved <- NULL
  accepted <- 0L
  reason <- "no_gain"

  # Initialize model object
  model <- ibss_initialize(data, params)
  if (isTRUE(params$pair_updates) && !is.null(params$model_init$pair)) {
    model$pair <- params$model_init$pair
    params <- ter_params(params)
  }

  # Initialize ELBO & tracking
  elbo     <- rep(as.numeric(NA), params$max_iter + 1)
  elbo[1]  <- -Inf
  tracking <- list()

  # Initialize runtime state (convergence tracking, cleaned up at finalization)
  model$runtime <- list(
    prev_elbo  = -Inf,
    prev_alpha = model$alpha
  )
  # A cold start already multiplied the all-zero coefficient vector.
  if (fixed_design(data) && is.null(params$model_init) && all(model$mu == 0))
    model$runtime$zero <- model[[detect_fitted_field(model)]]

  share_er2 <- (identical(class(data), "individual") || identical(class(data), "ss")) &&
    isTRUE(params$estimate_residual_variance) && !isTRUE(params$use_NIG) &&
    identical(params$unmappable_effects, "none")

  # Main IBSS iteration loop
  for (iter in seq_len(params$max_iter)) {
    # Store iteration snapshot for track_fit
    tracking <- track_ibss_fit(data, params, model, tracking, iter, elbo)

    if (isTRUE(params$use_NIG))
      model$runtime$previous <- model[c("alpha", "mu", "mu2", "V")]

    # Update all L effects
    if (is.null(saved)) {
      model <- ibss_fit(data, params, model)
    } else {
      model <- tryCatch(ibss_fit(data, params, model),
                        susie_prior_error = function(e) NULL)
      if (is.null(model)) {
        reason <- "check_prior"
        break
      }
    }
    if (isTRUE(params$use_NIG))
      model$sigma2 <- mean(model$rv)

    # Only the objective and variance update score the same posterior.
    scoring <- data
    if (share_er2 && is.null(model$shat2_inflation))
      scoring$er2 <- get_ER2(data, model)
    # Initial omega can use var(y) instead of the requested residual variance.
    if (identical(params$unmappable_effects, "inf") && fixed_design(data) &&
        identical(model$omega_var, model$tau2 * data$eigen_values + model$sigma2))
      scoring$inf_weights <- model$predictor_weights
    score <- if (is.null(saved)) get_objective else ter_objective
    elbo[iter + 1] <- score(scoring, params, model)
    if (!is.null(saved) && !is.finite(elbo[iter + 1])) {
      reason <- "nonfinite"
      break
    }
    model <- check_convergence(data, params, model, elbo, iter)

    # Update convergence state for next iteration
    model$runtime$prev_elbo  <- elbo[iter + 1]
    model$runtime$prev_alpha <- model$alpha

    if (model$converged) {
      if (!ter) break
      reason <- "no_gain"
      if (!is.null(saved)) {
        if (elbo[iter + 1] <= saved$value + params$tol) break
        if (!is.null(params$ter_check)) {
          report <- params$ter_check(model)
          if (identical(report, FALSE)) {
            reason <- "reliability"
            break
          }
          model$ter_report <- report
        }
        accepted <- accepted + 1L
        saved <- NULL
      }
      if (params$pair_updates) params <- ter_params(params)
      proposal <- propose_ter_refinement(data, params, model)
      if (is.null(proposal)) break
      trial <- proposal$trial
      value <- if (is.null(trial)) -Inf else ter_objective(data, params, trial)
      if (!is.finite(value) || !is.finite(proposal$margin)) {
        reason <- "nonfinite"
        break
      }
      if (value <= elbo[iter + 1] + proposal$margin + params$tol) break

      if (!tryCatch(validate_prior(data, params, trial),
                    susie_prior_error = function(e) FALSE)) {
        reason <- "check_prior"
        break
      }
      # Commit the proposal only after IBSS has converged again.
      saved <- list(model = model, iter = iter, value = elbo[iter + 1])
      reason <- "max_iter"
      model <- trial
      model$runtime <- list(prev_elbo = value, prev_alpha = model$alpha,
                            ter = model$runtime$ter, zero = model$runtime$zero,
                            products = model$runtime$products)
      model$converged <- FALSE
      model$convergence_reason <- NULL
      elbo[iter + 1] <- value
      next
    }

    # Update variance components if not converged.
    # The method itself checks params to decide what to update,
    # allowing S3 overrides to update additional model parameters
    model <- update_model_variance(scoring, params, model)

  }

  if (!is.null(saved)) {
    model <- saved$model
    iter <- saved$iter
    elbo[iter + 1] <- saved$value
    if (params$track_fit) tracking <- tracking[seq_len(iter)]
  }
  if (ter) model$ter <- list(accepted = accepted,
                            reason = if (model$converged) reason else "max_iter")

  # SuSiE-ash: final Mr.ASH pass on the sparse fit the loop ended with.
  if (isTRUE(params$unmappable_effects %in% c("ash", "ash_filter_archived")))
    model <- run_final_ash_pass(data, params, model)

  # Check final convergence status. Emit both the cosmetic colored
  # message and a real R warning() so callers can `suppressWarnings()`
  # or `expect_warning()` on it (mirrors the Q_art artifact pattern in
  # rss_mismatch.R).
  if (!model$converged) {
    algorithm <- if (isTRUE(params$use_NIG)) "GIBSS" else "IBSS"
    msg <- paste(algorithm, "algorithm did not converge in", params$max_iter, "iterations!")
    warning_message(msg)
    warning(msg, call. = FALSE)
  }

  # Set ELBO from iterations
  model$elbo <- elbo[2:(iter + 1)]

  # Zero out effects with negligible prior variance
  model <- trim_null_effects(data, params, model)

  model <- ibss_finalize(data, params, model, elbo, iter, tracking)

  # Run refinement if requested
  if (isTRUE(params$refine) && !is.null(model$sets) && length(model$sets$cs) > 0) {
    model <- run_refine(model, data, params)
  }

  return(model)
}

# A new or resumed pair uses the same Gaussian objective.
ter_params <- function(params) {
  params$estimate_prior_method <- "EM"
  params$convergence_method <- "elbo"
  params
}

# Reject an infinite trial objective without masking unrelated errors.
ter_objective <- function(data, params, model) {
  tryCatch(get_objective(data, params, model), susie_elbo_error = function(e) -Inf)
}
