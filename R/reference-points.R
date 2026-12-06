#' Specify annual biology and fishery schedules for reference points
#'
#' @param M Natural mortality at age (instantaneous annual rates) in consecutive
#'   ages from recruitment to the terminal age.
#' @param selectivity Numeric age vector or age-by-fishing-fleet matrix. For
#'   matrices, supply each fleet's age-specific F per unit of the common F
#'   multiplier, including its relative effort allocation. Exclude survey fleets.
#' @param maturity,spawning_weight Proportion mature and spawning weight at age.
#' @param catch_weight Catch weight vector, or matrix matching selectivity.
#' @param female_fraction Scalar or age vector. Use 1 if the spawning schedule
#'   already incorporates the female fraction or uses a female-only population.
#' @param spawn_fraction Fraction of the year before spawning.
#' @param plus_group Whether the terminal age accumulates survivors.
#' @param scale Normalize the sum of fleet selectivities across ages to mean
#'   one, peak one, or leave it as supplied. Applies the same factor to all fleets.
#' @return An input specification for [calculate_reference_points()].
#' @export
reference_point_inputs <- function(M, selectivity, maturity, spawning_weight,
                                   catch_weight, female_fraction = 1,
                                   spawn_fraction = 0, plus_group = TRUE,
                                   scale = c("as_supplied", "mean_one", "peak_one")) {
  scale <- match.arg(scale)
  n <- length(M)
  age_vector <- function(x, label, size = n, upper = Inf) {
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) ||
        !length(x) %in% size || any(!is.finite(x) | x < 0 | x > upper)) {
      stop(label, " must be a finite nonnegative vector of the required length.", call. = FALSE)
    }
    x
  }
  if (n < 2L) stop("Supply at least two consecutive ages.", call. = FALSE)
  M <- age_vector(M, "M")
  maturity <- age_vector(maturity, "maturity", upper = 1)
  spawning_weight <- age_vector(spawning_weight, "spawning_weight")
  female_fraction <- rep_len(age_vector(female_fraction, "female_fraction", c(1L, n), 1), n)
  spawn_fraction <- age_vector(spawn_fraction, "spawn_fraction", 1L, 1)
  if (!is.logical(plus_group) || length(plus_group) != 1L || is.na(plus_group)) {
    stop("plus_group must be TRUE or FALSE.", call. = FALSE)
  }
  if (plus_group && M[n] <= 0) stop("Unfished plus group requires positive terminal M.")
  if (is.null(dim(selectivity))) selectivity <- matrix(age_vector(selectivity, "selectivity"), n)
  if (is.null(dim(catch_weight))) catch_weight <- matrix(age_vector(catch_weight, "catch_weight"), n)
  if (!is.matrix(selectivity) || !is.matrix(catch_weight) ||
      !is.numeric(selectivity) || !is.numeric(catch_weight) ||
      nrow(selectivity) != n || !identical(dim(selectivity), dim(catch_weight)) ||
      any(!is.finite(selectivity) | selectivity < 0) ||
      any(!is.finite(catch_weight) | catch_weight < 0)) {
    stop("Selectivity and catch weights must be matching nonnegative age-by-fleet schedules.")
  }
  if (!any(selectivity > 0 & catch_weight > 0)) stop("No selected age has positive catch weight.")
  mature_weight <- female_fraction * maturity * spawning_weight
  if (!any(mature_weight > 0)) stop("No age has positive mature spawning weight.")
  factor <- switch(scale, as_supplied = 1, mean_one = mean(rowSums(selectivity)),
                   peak_one = max(rowSums(selectivity)))
  structure(list(M = M, selectivity = selectivity / factor, mature_weight = mature_weight,
                 catch_weight = catch_weight, spawn_fraction = spawn_fraction,
                 plus_group = plus_group, scale = scale, scale_factor = factor),
            class = "fims_reference_inputs")
}

rp_scalar <- function(x, name, lower = 0, upper = Inf, strict = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (strict && x == lower)) {
    stop("Invalid ", name, ".", call. = FALSE)
  }
  x
}

rp_numbers <- function(Z, plus_group) {
  n <- length(Z)
  N <- exp(-c(0, cumsum(Z[-n])))
  if (plus_group) N[n] <- N[n] / -expm1(-Z[n])
  N
}

rp_evaluate <- function(inputs, F) {
  Fa <- F * inputs$selectivity
  Z <- inputs$M + rowSums(Fa)
  N <- rp_numbers(Z, inputs$plus_group)
  removal <- rep(1, length(Z))
  pos <- Z > 0
  removal[pos] <- -expm1(-Z[pos]) / Z[pos]
  c(spr = sum(N * exp(-inputs$spawn_fraction * Z) * inputs$mature_weight),
    ypr = sum(N * removal * Fa * inputs$catch_weight))
}

#' Calculate spawning-per-recruit and stock-recruitment reference points
#'
#' @param inputs A [reference_point_inputs()] specification.
#' @param mean_recruitment Arithmetic mean recruitment over the intended
#'   management window, on the same scale as the spawning biomass calculation.
#'   This sets B100 and SPR-proxy biomass levels and is independent of R0.
#' @param targets Unique proportions strictly between zero and one.
#' @param srr Optional list with `type` ("beverton_holt" or "ricker"), `R0`,
#'   `steepness`, and optionally `phi0`, the unfished spawning biomass per
#'   recruit used in the fitted SRR. When omitted, use the supplied biology
#'   at F = 0. Supply the fitted value when changing reference biology.
#' @param max_F Upper search bound on the selected fishing-mortality scale.
#' @param grid_size Number of intervals in the log-spaced equilibrium yield search.
#' @return A list with B100, SPR reference points with F and B on the requested
#'   scales, and (if requested) equilibrium MSY, BMSY, FMSY and search status.
#' @details Proxy biomass is mean recruitment times spawning biomass per recruit.
#'   SRR equilibrium uses the positive solution of R = SRR(R * SPR(F))
#'   where it exists, otherwise zero. Ricker results are deterministic
#'   equilibria; their dynamical stability is reported separately.
#' @export
calculate_reference_points <- function(inputs, mean_recruitment = NULL,
                                       targets = c(0.35, 0.40), srr = NULL,
                                       max_F = 10, grid_size = 256L) {
  stopifnot(inherits(inputs, "fims_reference_inputs"))
  if (!is.null(mean_recruitment)) rp_scalar(mean_recruitment, "mean_recruitment")
  rp_scalar(max_F, "max_F", strict = TRUE)
  rp_scalar(grid_size, "grid_size", lower = 16)
  if (grid_size != floor(grid_size)) stop("grid_size must be an integer.")
  if (!is.numeric(targets) || any(!is.finite(targets) | targets <= 0 | targets >= 1) ||
      anyDuplicated(targets)) stop("Supply unique SPR targets between zero and one.")
  phi0 <- unname(rp_evaluate(inputs, 0)["spr"])
  rp_scalar(phi0, "unfished spawning biomass per recruit", strict = TRUE)
  root <- function(target) {
    gap <- function(F) rp_evaluate(inputs, F)["spr"] / phi0 - target
    if (gap(max_F) > 0) return(NA_real_)
    stats::uniroot(gap, c(0, max_F), tol = 1e-11)$root
  }
  F <- vapply(targets, root, numeric(1))
  b100 <- if (is.null(mean_recruitment)) NA_real_ else mean_recruitment * phi0
  out <- list(
    selectivity_scale = inputs$scale, unfished_spr = phi0, B100 = b100,
    spr = data.frame(target = targets, F = F,
                     peak_F = F * max(rowSums(inputs$selectivity)),
                     B = b100 * targets,
                     status = ifelse(is.na(F), "target_not_bracketed", "ok"))
  )
  if (!is.null(srr)) {
    out$msy <- rp_msy(inputs, srr, phi0, max_F, grid_size)
  }
  out
}

rp_msy <- function(inputs, srr, phi0, max_F, grid_size) {
  type <- match.arg(srr$type, c("beverton_holt", "ricker"))
  R0 <- rp_scalar(srr$R0, "SRR R0", strict = TRUE)
  h <- rp_scalar(srr$steepness, "SRR steepness", 0.2,
                 if (type == "beverton_holt") 1 else Inf, strict = TRUE)
  fit_phi0 <- if (is.null(srr$phi0)) phi0 else rp_scalar(srr$phi0, "SRR phi0", strict = TRUE)
  B0 <- R0 * fit_phi0
  if (!is.finite(B0)) stop("SRR B0 exceeds the numeric range.")
  k <- (log(h) - log(0.2)) / 0.8
  equilibrium <- function(F) {
    rates <- rp_evaluate(inputs, F)
    phi <- unname(rates["spr"])
    p <- phi / fit_phi0
    r <- if (p == 0) 0 else if (type == "beverton_holt") {
      max(0, (4 * h * p - (1 - h)) / (5 * h - 1) / p)
    } else {
      max(0, (1 + log(p) / k) / p)
    }
    R <- R0 * r
    c(B = R * phi, R = R, yield = R * unname(rates["ypr"]))
  }
  yield <- function(F) unname(equilibrium(F)["yield"])
  # Search around each positive grid maximum and include both boundaries.
  # A log1p grid resolves small fishing rates over a wide range.
  replacement_spr <- fit_phi0 * if (type == "beverton_holt") {
    (1 - h) / (4 * h)
  } else exp(-k)
  gap <- function(F) unname(rp_evaluate(inputs, F)["spr"]) - replacement_spr
  limit <- if (gap(0) > 0 && gap(max_F) < 0) {
    stats::uniroot(gap, c(0, max_F), tol = 1e-13)$root
  } else max_F
  grid <- expm1(seq(0, log1p(limit), length.out = grid_size + 1L))
  grid[length(grid)] <- limit
  y <- vapply(grid, yield, numeric(1))
  i <- seq.int(2L, length(grid) - 1L)
  peaks <- i[y[i] > 0 & y[i] >= y[i - 1L] & y[i] >= y[i + 1L] &
               (y[i] > y[i - 1L] | y[i] > y[i + 1L])]
  # Always optimize the first interval: a weak SRR can collapse before the
  # first positive grid point. Include the endpoints of the whole search.
  intervals <- rbind(c(1L, 2L), c(length(grid) - 1L, length(grid)),
                     cbind(peaks - 1L, peaks + 1L))
  roots <- apply(intervals, 1L, function(j) {
    stats::optimize(yield, grid[j], maximum = TRUE, tol = 1e-12)$maximum
  })
  candidates <- c(0, max_F, roots)
  Y <- vapply(candidates, yield, numeric(1))
  F <- candidates[which.max(Y)]
  status <- if (max(Y) <= 0) "no_positive_yield" else if (F == max_F) {
    "search_upper_bound"
  } else "interior"
  ans <- equilibrium(F)
  # For an age-structured Ricker model the full Jacobian, not the scalar
  # SRR slope alone, determines local stability.
  stable <- if (status == "no_positive_yield") NA else {
    Z <- inputs$M + F * rowSums(inputs$selectivity)
    n <- length(Z)
    J <- matrix(0, n, n)
    slope <- if (type == "ricker") {
      (1 - k * ans[["B"]] / B0) / rp_evaluate(inputs, F)[["spr"]]
    } else {
      (1 - h) * fit_phi0 / (4 * h * rp_evaluate(inputs, F)[["spr"]]^2)
    }
    J[1L, ] <- slope * exp(-inputs$spawn_fraction * Z) * inputs$mature_weight
    J[cbind(2:n, 1:(n - 1L))] <- exp(-Z[-n])
    if (inputs$plus_group) J[n, n] <- exp(-Z[n])
    max(Mod(eigen(J, only.values = TRUE)$values)) < 1
  }
  data.frame(type = type, Fmsy = if (status == "no_positive_yield") NA_real_ else F,
             Bmsy = ans[["B"]], MSY = ans[["yield"]], Rmsy = ans[["R"]],
             B0_srr = B0, B0_reference_equilibrium = equilibrium(0)[["B"]],
             peak_Fmsy = if (status == "no_positive_yield") NA_real_ else
               F * max(rowSums(inputs$selectivity)),
             locally_stable = stable, status = status, search_max_F = max_F)
}

#' Calculate a dynamic unfished spawning biomass trajectory
#'
#' @param schedules List of annual [reference_point_inputs()] specifications
#'   with the same ages and plus-group convention.
#' @param recruitment Scalar or vector of age-entry recruitment under the
#'   explicitly chosen unfished counterfactual, ordered as `years`.
#' @param years Consecutive years corresponding to the schedules.
#' @param initial_numbers Optional first-year numbers including that year's
#'   recruits. Defaults to equilibrium under first-year M and recruitment.
#' @return A list with an annual B0 table and start-of-year numbers at age.
#' @details Survival uses the preceding year's natural mortality at source age.
#'   This is independent of the constant mean-recruitment B100 proxy. A realized
#'   recruitment series is a conditional no-fishing counterfactual, not the
#'   same as FIMS default trajectory, which inserts constant R0.
#' @export
dynamic_unfished_biomass <- function(schedules, recruitment, years = seq_along(schedules),
                                     initial_numbers = NULL) {
  n <- length(schedules)
  if (n == 0L || !all(vapply(schedules, inherits, logical(1), "fims_reference_inputs"))) {
    stop("Supply annual reference-point schedules.")
  }
  if (!is.numeric(years) || length(years) != n || any(!is.finite(years)) ||
      any(diff(years) != 1) || any(years != floor(years))) stop("Supply consecutive years.")
  if (!is.numeric(recruitment) || !length(recruitment) %in% c(1L, n) ||
      any(!is.finite(recruitment) | recruitment < 0)) stop("Invalid unfished recruitment.")
  R <- rep_len(recruitment, n)
  ages <- length(schedules[[1L]]$M)
  plus <- schedules[[1L]]$plus_group
  if (!all(vapply(schedules, function(x) length(x$M) == ages && x$plus_group == plus, logical(1)))) {
    stop("Ages and the plus group must match across years.")
  }
  first <- schedules[[1L]]
  N <- matrix(0, nrow = n, ncol = ages, dimnames = list(years, NULL))
  if (is.null(initial_numbers)) {
    initial_numbers <- R[1L] * rp_numbers(first$M, plus)
  } else if (!is.numeric(initial_numbers) || length(initial_numbers) != ages ||
             any(!is.finite(initial_numbers) | initial_numbers < 0) ||
             initial_numbers[1L] != R[1L]) stop("Initial numbers must include first-year recruitment.")
  N[1L, ] <- initial_numbers
  B0 <- numeric(n)
  for (i in seq_len(n)) {
    x <- schedules[[i]]
    B0[i] <- sum(N[i, ] * exp(-x$spawn_fraction * x$M) * x$mature_weight)
    if (i < n) {
      survivors <- N[i, ] * exp(-x$M)
      N[i + 1L, ] <- c(R[i + 1L], survivors[-ages])
      if (plus) N[i + 1L, ages] <- N[i + 1L, ages] + survivors[ages]
    }
  }
  list(biomass = data.frame(year = years, recruitment = R, B0_dynamic = B0),
       numbers_at_age = N)
}

#' Apply the Tier 3 fishing-rate ramp
#'
#' @param B Spawning biomass on the same timing and scale as B40.
#' @param B40 Positive B40 biomass reference point.
#' @param F35,F40 Fishing mortality at the respective SPR targets, with common scaling.
#' @param alpha Lower biomass cutoff as a fraction of B40.
#' @return Tier, ramp multiplier, F for OFL and maximum F for ABC.
#' @details The calculation applies the control rule to the supplied biomass.
#'   When forecast spawning biomass depends on within-year F, use
#'   [project_tier3_catch()] to solve each rate against its own biomass.
#' @export
tier3_fishing_rates <- function(B, B40, F35, F40, alpha = 0.05) {
  rp_scalar(B, "B")
  rp_scalar(B40, "B40", strict = TRUE)
  rp_scalar(F35, "F35")
  rp_scalar(F40, "F40", upper = F35)
  rp_scalar(alpha, "alpha", upper = 1)
  if (alpha == 1) stop("alpha must be less than one.")
  ratio <- B / B40
  multiplier <- if (B <= alpha * B40) 0 else max(0, min(1, (ratio - alpha) / (1 - alpha)))
  list(tier = if (B > B40) "3a" else if (B > alpha * B40) "3b" else "3c",
       biomass_ratio = ratio, multiplier = multiplier,
       F_OFL = F35 * multiplier, max_F_ABC = F40 * multiplier)
}

#' Project one year's catch under the Tier 3 rule
#'
#' @param inputs A [reference_point_inputs()] specification.
#' @param numbers_at_age Projected start-of-year abundance at age, including
#'   recruitment; retain the same unit convention as B40.
#' @param B40,F35,F40,alpha As in [tier3_fishing_rates()].
#' @return One row each for OFL and max ABC, with F, spawning biomass at that F,
#'   catch biomass, and the corresponding Tier 3 classification.
#' @details When F reduces spawning biomass within the year, solve
#'   F = F_limit times the ramp evaluated at spawning biomass under F.
#'   Each catch uses the fleet-specific Baranov equation.
#' @export
project_tier3_catch <- function(inputs, numbers_at_age, B40, F35, F40, alpha = 0.05) {
  stopifnot(inherits(inputs, "fims_reference_inputs"))
  N <- numbers_at_age
  if (!is.numeric(N) || !is.null(dim(N)) || length(N) != length(inputs$M) ||
      any(!is.finite(N) | N < 0)) stop("Invalid projection numbers at age.")
  Z <- function(F) inputs$M + F * rowSums(inputs$selectivity)
  B <- function(F) sum(N * exp(-inputs$spawn_fraction * Z(F)) * inputs$mature_weight)
  tier <- function(F) tier3_fishing_rates(B(F), B40, F35, F40, alpha)
  calc <- function(limit, label) {
    residual <- function(F) F - limit * tier(F)$multiplier
    F <- if (limit == 0 || residual(0) == 0) 0 else if (residual(limit) == 0) {
      limit
    } else stats::uniroot(residual, c(0, limit), tol = 1e-12)$root
    z <- Z(F)
    removal <- rep(1, length(z))
    pos <- z > 0
    removal[pos] <- -expm1(-z[pos]) / z[pos]
    data.frame(rule = label, F = F, spawning_biomass = B(F),
               catch_biomass = sum(N * removal * F * inputs$selectivity * inputs$catch_weight),
               tier = tier(F)$tier)
  }
  rbind(calc(F35, "OFL"), calc(F40, "max_ABC"))
}
