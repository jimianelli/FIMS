#' Calculate standard reference points for a fitted TMB FIMS population
#'
#' @param fit A `FIMSFit` whose estimates are available through [get_model_output()].
#' @param inputs Reference or projection-year schedules from
#'   [reference_point_inputs()]. Choose the biology and fleet allocation explicitly.
#' @param population_id Population module ID. Required if the fit has multiple populations.
#' @param recruitment_years Age-entry years to average for the SPR biomass proxies.
#'   Required to calculate B100 and B targets. Includes only the years requested.
#' @param use_srr Use the fitted Beverton-Holt relationship, anchored to first-year
#'   fitted unfished spawning biomass. Set FALSE for an SPR-only analysis.
#' @param n_draws Number of joint fixed-effect draws for approximate MSY
#'   intervals (0 skips them). These intervals condition on all schedules and
#'   the SRR's fitted unfished spawning biomass per recruit. For uncertainty
#'   in those schedules use [fmsy_uncertainty()] with a custom evaluator.
#' @param ... Additional arguments to [calculate_reference_points()].
#' @return As in [calculate_reference_points()], plus FIMS's annual dynamic B0
#'   output (with fitted SSB) and the recruitment average and years used.
#' @details Reads fitted values without changing the objective or re-running the
#'   optimizer. FIMS native B0 uses constant R0 and its native spawning timing;
#'   the SPR proxy uses the supplied reference biology and mean recruitment.
#' @export
fims_reference_points <- function(fit, inputs, population_id = NULL,
                                  recruitment_years = NULL, use_srr = TRUE, n_draws = 0L, ...) {
  if (!inherits(fit, "FIMSFit")) stop("Supply a FIMSFit object.")
  if (!is.logical(use_srr) || length(use_srr) != 1L || is.na(use_srr)) {
    stop("use_srr must be TRUE or FALSE.")
  }
  rp_scalar(n_draws, "n_draws")
  if (n_draws == 1L || n_draws != floor(n_draws)) stop("n_draws must be 0 or an integer >= 2.")
  if (!use_srr && n_draws > 0L) stop("MSY uncertainty requires an SRR.")
  model <- jsonlite::fromJSON(get_model_output(fit), simplifyVector = FALSE)
  pops <- model$populations
  ids <- vapply(pops, function(p) as.numeric(p$module_id), numeric(1))
  if (is.null(population_id) && length(ids) == 1L) population_id <- ids[1L]
  if (length(population_id) != 1L || !population_id %in% ids) {
    stop("Supply a population_id matching one fitted population.")
  }
  pop <- pops[[match(population_id, ids)]]
  years <- unlist(model$year, use.names = FALSE)
  ages <- unlist(pop$age, use.names = FALSE)
  if (!length(years) || any(!is.finite(years)) || anyDuplicated(years) ||
      length(ages) != length(inputs$M) || any(diff(ages) != 1)) {
    stop("Fitted years and ages must align with the supplied schedules.")
  }
  value <- function(name, dims) {
    q <- pop$derived_quantities[vapply(pop$derived_quantities, function(z) {
      identical(z$name, name)
    }, logical(1))]
    if (length(q) != 1L ||
        !identical(as.integer(unlist(q[[1L]]$dimensionality$dimensions)), as.integer(dims))) {
      stop("Unable to read fitted dimensions for ", name, ".")
    }
    z <- vapply(q[[1L]]$value, function(v) if (is.null(v)) NA_real_ else as.numeric(v), numeric(1))
    if (length(z) != prod(dims) || any(!is.finite(z))) stop("Invalid fitted ", name, ".")
    z
  }
  dyn <- value("unfished_spawning_biomass", length(years))
  ssb <- value("spawning_biomass", length(years))
  rbar <- NULL
  if (!is.null(recruitment_years)) {
    if (!length(recruitment_years) || anyDuplicated(recruitment_years) ||
        !all(recruitment_years %in% years)) {
      stop("Recruitment years must identify unique fitted age-entry values.")
    }
    r <- matrix(value("numbers_at_age", c(length(years), length(ages))),
                ncol = length(ages), byrow = TRUE)[, 1L]
    rbar <- mean(r[match(recruitment_years, years)])
  }
  srr <- NULL
  if (use_srr) {
    id <- pop$recruitment_id
    pars <- model$recruitment[vapply(model$recruitment, function(r) {
      identical(as.numeric(r$module_id), as.numeric(id))
    }, logical(1))]
    if (length(pars) != 1L || !identical(pars[[1L]]$module_type, "Beverton-Holt")) {
      stop("Fitted SRR adapter supports Beverton-Holt; use use_srr = FALSE otherwise.")
    }
    labels <- c("log_rzero", "logit_steep")
    pr <- pars[[1L]]$parameters
    idx <- match(labels, vapply(pr, function(z) z$name, character(1)))
    if (anyNA(idx)) stop("Unable to identify fitted SRR parameters.")
    vals <- lapply(pr[idx], function(z) {
      if (length(z$values) != 1L) stop("Expected scalar fitted SRR parameters.")
      z$values[[1L]]
    })
    theta <- vapply(vals, function(z) z$estimated_value, numeric(1))
    make_srr <- function(theta, phi0) {
      list(type = "beverton_holt", R0 = exp(theta[1L]),
           steepness = 0.2 + 0.8 * stats::plogis(theta[2L]), phi0 = phi0)
    }
    srr <- make_srr(theta, rp_scalar(dyn[1L], "initial fitted B0", strict = TRUE) / exp(theta[1L]))
  }
  out <- calculate_reference_points(inputs, mean_recruitment = rbar, srr = srr, ...)
  if (n_draws > 0L) {
    fixed <- vapply(vals, function(z) identical(z$estimation_type, "fixed_effects"), logical(1))
    const <- vapply(vals, function(z) identical(z$estimation_type, "constant"), logical(1))
    if (!all(fixed | const)) stop("Supply custom joint draws for random or linked SRR effects.")
    if (any(fixed)) {
      keys <- paste("Recruitment", id, labels, vapply(vals, function(z) z$id, numeric(1)), sep = ".")
      draws <- fims_fixed_effect_draws(fit, n_draws)
      cols <- match(keys[fixed], colnames(draws))
      if (anyNA(cols)) stop("Unable to align fitted SRR parameters with the TMB covariance.")
      out$srr_uncertainty <- fmsy_uncertainty(draws[, cols, drop = FALSE], function(row) {
        th <- theta
        th[fixed] <- row
        calculate_reference_points(inputs, srr = make_srr(th, srr$phi0), ...)
      })
      out$srr_uncertainty$conditioning <- "Reference schedules and fitted SRR phi0 held fixed"
      out$srr_uncertainty$n_estimated_srr_parameters <- sum(fixed)
    } else {
      out$srr_uncertainty <- list(status = "SRR parameters fixed; no SRR parameter uncertainty to propagate")
    }
  }
  out$dynamic_B0 <- data.frame(year = years, B0_dynamic = dyn,
                              spawning_biomass = ssb,
                              depletion_dynamic = ifelse(dyn > 0, ssb / dyn, NA_real_))
  out$mean_recruitment <- rbar
  out$recruitment_years <- recruitment_years
  out$srr <- srr
  out
}

#' Propagate joint uncertainty through the FMSY calculation
#'
#' @param draws A numeric matrix of joint parameter draws, one row per draw.
#'   Draws may be posterior samples, bootstrap estimates or joint TMB draws.
#' @param evaluate Function of one parameter row that returns the result of
#'   [calculate_reference_points()] with an SRR, rebuilding all schedules and
#'   SRR quantities that are uncertain.
#' @param probs Quantiles for the retained draws.
#' @return Draw-level estimates and status, counts, and interval summaries.
#'   A finite upper-bound optimum is flagged, excluded from the interval, and
#'   counted. Unstable Ricker equilibria are included and counted separately.
#' @export
fmsy_uncertainty <- function(draws, evaluate, probs = c(0.025, 0.5, 0.975)) {
  if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 2L ||
      ncol(draws) < 1L || any(!is.finite(draws)) ||
      !is.function(evaluate) || !is.numeric(probs) ||
      !length(probs) || any(!is.finite(probs) | probs < 0 | probs > 1)) {
    stop("Supply a finite joint draw matrix, evaluator, and valid quantiles.")
  }
  keys <- c("Fmsy", "Bmsy", "MSY")
  rows <- lapply(seq_len(nrow(draws)), function(i) {
    tryCatch({
      x <- evaluate(draws[i, ])$msy
      if (!is.data.frame(x) || nrow(x) != 1L ||
          !all(c(keys, "status", "locally_stable") %in% names(x))) {
        stop("Evaluator must return one equilibrium MSY result.")
      }
      data.frame(draw = i, x[c(keys, "status", "locally_stable")], error = NA_character_)
    }, error = function(e) {
      data.frame(draw = i, Fmsy = NA_real_, Bmsy = NA_real_, MSY = NA_real_,
                 status = "error", locally_stable = NA, error = conditionMessage(e))
    })
  })
  values <- do.call(rbind, rows)
  use <- values$status == "interior" & apply(is.finite(as.matrix(values[keys])), 1L, all)
  intervals <- lapply(values[keys], function(x) {
    if (sum(use) < 2L) rep(NA_real_, length(probs)) else
      stats::quantile(x[use], probs, names = FALSE)
  })
  list(draws = values, status = table(values$status), n_used = sum(use),
       n_unstable = sum(!values$locally_stable[use], na.rm = TRUE),
       quantiles = data.frame(probability = probs, as.data.frame(intervals)))
}

#' Generate joint Gaussian draws of fixed effects from a TMB FIMS fit
#'
#' @param fit A fitted `FIMSFit` with a positive-definite fixed-effect covariance.
#' @param n_draws Number of draws. Set a seed before calling for reproducibility.
#' @return Matrix of draws in the original TMB fixed-effect ordering and scale.
#' @details This is a local Gaussian approximation using the fixed effects'
#'   joint covariance. It does not sample random effects. To propagate
#'   uncertainty from random effects or recruitment-year averaging over random
#'   effects, supply joint posterior or bootstrap draws to [fmsy_uncertainty()].
#'   Fixed entries, parameter transforms and schedule construction belong in
#'   the evaluator. Bounds are not silently imposed on the draws.
#' @export
fims_fixed_effect_draws <- function(fit, n_draws = 1000L) {
  if (!inherits(fit, "FIMSFit")) stop("Supply a FIMSFit object.")
  rp_scalar(n_draws, "n_draws", lower = 2)
  if (n_draws != floor(n_draws)) stop("n_draws must be an integer.")
  sd <- get_sdreport(fit)
  mu <- sd$par.fixed
  V <- sd$cov.fixed
  p <- length(mu)
  if (!p || any(!is.finite(mu)) || !is.matrix(V) || !isSymmetric(unname(V)) ||
      any(dim(V) != p) || any(!is.finite(V))) stop("TMB fixed-effect covariance is unavailable.")
  U <- tryCatch(chol(V), error = function(e) stop("TMB fixed-effect covariance is not positive definite."))
  draws <- sweep(matrix(stats::rnorm(n_draws * p), n_draws) %*% U, 2L, mu, "+")
  colnames(draws) <- names(mu)
  draws
}
