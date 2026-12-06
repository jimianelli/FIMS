#' @description Compare the SPR and Baranov kernels to direct calculations.
test_that("SPR, age-varying mortality, plus group and two fleets agree", {
  M <- c(0.1, 0.25, 0.4)
  s <- cbind(c(0, 0.2, 0.5), c(0.1, 0.6, 0.1))
  w <- cbind(c(0.5, 2, 5), c(0.7, 3, 8))
  x <- reference_point_inputs(M, s, c(0, 0.4, 1), c(1, 2, 3), w, 0.5, 0.25)
  F <- 0.6
  z <- M + F * rowSums(s)
  n <- c(1, exp(-z[1]), exp(-sum(z[1:2])) / (1 - exp(-z[3])))
  expect_equal(rp_evaluate(x, F)[["spr"]], sum(n * c(0, 0.4, 1.5) * exp(-z / 4)))
  expected <- sum(n * F * s * (1 - exp(-z)) / z * w)
  expect_equal(rp_evaluate(x, F)[["ypr"]], expected)
  r <- calculate_reference_points(x, 60)
  expect_equal(r$B100, 60 * rp_evaluate(x, 0)[["spr"]])
  expect_equal(r$spr$B, c(0.35, 0.40) * r$B100)
  expect_true(r$spr$F[1] > r$spr$F[2])
  xr <- reference_point_inputs(M, s, c(0, 0.4, 1), c(1, 2, 3), w, 0.5, 0.25,
                                scale = "mean_one")
  rr <- calculate_reference_points(xr, 60)
  expect_equal(rr$spr$peak_F, r$spr$peak_F, tolerance = 1e-10)
  expect_identical(calculate_reference_points(x, 60, max_F = 0.01)$spr$status,
                   rep("target_not_bracketed", 2))
})

#' @description Verify dynamic B0 lag, plus-group carryover and equilibrium.
test_that("dynamic B0 tracks recruitment and natural survival cohorts", {
  x <- reference_point_inputs(c(0.2, 0.4, 0.3), c(0.1, 0.8, 1), c(0, 1, 1),
                              c(1, 2, 3), c(1, 2, 3), spawn_fraction = 0.25)
  y <- x
  y$M <- c(0.5, 0.1, 0.6)
  d <- dynamic_unfished_biomass(list(x, y, y), c(10, 30, 2), 2025:2027)
  expect_equal(unname(d$numbers_at_age[2, 2]), 10 * exp(-0.2))
  expect_equal(unname(d$numbers_at_age[3, 2]), 30 * exp(-0.5))
  expect_equal(unname(d$numbers_at_age[3, 3]),
               sum(d$numbers_at_age[2, 2:3] * exp(-y$M[2:3])))
  expect_equal(d$biomass$B0_dynamic[2],
               sum(d$numbers_at_age[2, ] * exp(-y$M / 4) * y$mature_weight))
  eq <- dynamic_unfished_biomass(rep(list(x), 6), 10)
  expect_equal(eq$biomass$B0_dynamic, rep(calculate_reference_points(x, 10)$B100, 6))
  expect_error(dynamic_unfished_biomass(list(x, y), 10, c(2001, 2003)), "consecutive")
})

#' @description Tier 3 endpoints and the two implicit spawning biomass ramps.
test_that("Tier 3 uses the correct basis and catch at the solved rate", {
  expect_equal(tier3_fishing_rates(101, 100, 0.6, 0.5)$tier, "3a")
  expect_equal(tier3_fishing_rates(100, 100, 0.6, 0.5)$multiplier, 1)
  expect_equal(tier3_fishing_rates(52.5, 100, 0.6, 0.5)$max_F_ABC, 0.25)
  expect_equal(tier3_fishing_rates(5, 100, 0.6, 0.5)$F_OFL, 0)
  x <- reference_point_inputs(rep(0.2, 3), c(0.2, 0.9, 1), c(0, 1, 1),
                              rep(1, 3), rep(1, 3), spawn_fraction = 0.25)
  p <- project_tier3_catch(x, c(30, 30, 30), 100, 0.6, 0.5)
  expect_equal(p$F, c(0.6, 0.5) * (p$spawning_biomass / 100 - 0.05) / 0.95)
  expect_true(all(p$F > 0 & p$tier == "3b"))
  z <- x$M + p$F[1] * x$selectivity
  expect_equal(p$catch_biomass[1], sum(30 * p$F[1] * x$selectivity * (1 - exp(-z)) / z))
})

#' @description Check analytic SRR equilibria, maximization and a bounded search.
test_that("MSY uses the fitted SSBR baseline for Beverton-Holt and Ricker", {
  x <- reference_point_inputs(rep(0.2, 4), c(0.1, 0.5, 1, 1), c(0, 0.5, 1, 1),
                              1:4, 1:4, spawn_fraction = 0.3)
  phi0 <- 1.1 * rp_evaluate(x, 0)[["spr"]]
  for (type in c("beverton_holt", "ricker")) {
    srr <- list(type = type, R0 = 100, steepness = 0.7, phi0 = phi0)
    m <- calculate_reference_points(x, 120, srr = srr)$msy
    expect_identical(m$status, "interior")
    expect_true(m$locally_stable)
    Bzero <- 100 * phi0
    h <- 0.7
    rec <- if (type == "beverton_holt") {
      function(B) 4 * h * 100 * B / ((1 - h) * Bzero + (5 * h - 1) * B)
    } else {
      function(B) 100 * B / Bzero * exp(log(h / 0.2) / 0.8 * (1 - B / Bzero))
    }
    expect_equal(m$Rmsy, rec(m$Bmsy))
    expect_equal(m$Bmsy, m$Rmsy * rp_evaluate(x, m$Fmsy)[["spr"]])
    expect_true(all(vapply(c(-0.005, 0.005), function(delta) {
      p <- rp_evaluate(x, m$Fmsy + delta)
      R <- stats::uniroot(function(R) rec(R * p[["spr"]]) - R, c(1e-6, 1e6))$root
      m$MSY > R * p[["ypr"]]
    }, logical(1))))
    expect_equal(calculate_reference_points(x, 120, srr = srr, max_F = 0.001)$msy$status,
                 "search_upper_bound")
  }
})

#' @description Propagate joint draws and retain invalid and bounded results.
test_that("uncertainty records statuses without silently dropping draws", {
  x <- reference_point_inputs(rep(0.2, 4), c(0.1, 0.5, 1, 1), c(0, 0.5, 1, 1), 1:4, 1:4)
  draws <- cbind(h = c(0.5, 0.7, 0.8, 0.1), R0 = c(90, 100, 110, 99),
                 cap = c(10, 10, 0.001, 10))
  u <- fmsy_uncertainty(draws, function(row) calculate_reference_points(
    x, srr = list(type = "beverton_holt", R0 = row[["R0"]], steepness = row[["h"]]),
    max_F = row[["cap"]]
  ))
  expect_equal(u$n_used, 2)
  expect_equal(as.integer(u$status[c("error", "interior", "search_upper_bound")]), c(1, 2, 1))
  expect_true(all(diff(u$quantiles$Fmsy) > 0))
  u50 <- fmsy_uncertainty(draws[1:2, , drop = FALSE], function(row) {
    calculate_reference_points(x, srr = list(type = "beverton_holt",
                                              R0 = row[["R0"]], steepness = row[["h"]]))
  }, probs = 0.5)
  expect_equal(nrow(u50$quantiles), 1)
  expect_equal(u50$quantiles$Fmsy, u$quantiles$Fmsy[2])
  expect_gt(diff(range(u50$draws$Fmsy)), 0)
})

#' @description Read fitted TMB population output and associated SRR.
test_that("the FIMS adapter uses fitted numbers and native dynamic B0", {
  fit <- FIMS::fit_big_optimized
  x <- reference_point_inputs(rep(0.2, 12), seq(0.1, 1, length.out = 12),
                              seq(0, 1, length.out = 12), rep(0.005, 12), rep(0.005, 12))
  set.seed(18)
  a <- fims_reference_points(fit, x, recruitment_years = 2:20, n_draws = 12L)
  e <- FIMS::get_estimates(fit)
  native <- e[e$label == "unfished_spawning_biomass", ]
  rr <- e[which(e$label == "numbers_at_age" & e$age == 1 & e$year %in% 2:20), ]
  expect_equal(nrow(a$dynamic_B0), nrow(native))
  expect_equal(a$dynamic_B0$B0_dynamic, native$estimated)
  expect_equal(a$mean_recruitment, mean(rr$estimated))
  expect_equal(a$msy$B0_srr, native$estimated[1])
  expect_true(a$msy$Fmsy > 0)
  expect_equal(a$srr_uncertainty$n_used, 12)
  expect_equal(a$srr_uncertainty$n_estimated_srr_parameters, 1)
  expect_equal(stats::sd(a$srr_uncertainty$draws$Fmsy), 0, tolerance = 1e-6)
  expect_true(stats::sd(a$srr_uncertainty$draws$Bmsy) > 0)
  expect_error(fims_reference_points(fit, x, recruitment_years = 3000), "age-entry")
  draws <- fims_fixed_effect_draws(fit, 5)
  sd <- FIMS::get_sdreport(fit)
  expect_identical(colnames(draws), names(sd$par.fixed))
  expect_equal(dim(draws), c(5, length(sd$par.fixed)))
})
