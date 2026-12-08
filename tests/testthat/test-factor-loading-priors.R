test_that("all seven samplers use the requested loading variance", {
  for (model in c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc",
                  "stMsPGOcc", "svcMsPGOcc", "svcTMsPGOcc")) {
    case <- factor_model_case(model, n.chains = 1L)
    set.seed(183)
    default <- fit_factor_case(case)
    case$args$priors$lambda.var <- 1
    set.seed(183)
    standard <- fit_factor_case(case)
    expect_identical(default$lambda.samples, standard$lambda.samples)
    case$args$priors$lambda.var <- .09
    set.seed(183)
    tight <- fit_factor_case(case)
    expect_false(identical(tight$lambda.samples, standard$lambda.samples), info = model)
    expect_equal(tight$lambda.var, rep(.09, case$p.svc))
    for (bad in list(0, -1, Inf, NA_real_, numeric(0), "1", c(1, 2, 3))) {
      case$args$priors$lambda.var <- bad
      expect_error(fit_factor_case(case), "positive finite", info = model)
    }
    if (!case$svc) {
      case$args$priors$lambda.var <- c(1, 2)
      expect_error(fit_factor_case(case), "positive finite")
    }
  }
})

# With every species out of range at every site (range.ind = 0, supported by
# sfJSDM, svcMsPGOcc and svcTMsPGOcc), the loadings' full conditional is their
# prior, so the draws are iid: diagonals half-normal, lower triangle normal.
test_that("loading draws recover their priors, which can differ by SVC", {
  for (model in c("svcMsPGOcc", "svcTMsPGOcc", "sfJSDM")) {
    case <- factor_model_case(model, n.samples = 6000L, n.chains = 1L)
    case$args$data$y[] <- 0
    case$args$data$range.ind <- matrix(0, case$N, case$J)
    lambda.var <- if (case$svc) c(.25, 4) else 4
    case$args$priors$lambda.var <- lambda.var
    fit <- fit_factor_case(case)
    index <- factor_loading_indices(case$N, case$q, case$p.svc)
    for (k in seq_along(index$diagonal)) {
      scale <- rep(sqrt(lambda.var), each = case$q)[k]
      pit <- 2 * pnorm(fit$lambda.samples[, index$diagonal[k]] / scale) - 1
      expect_lt(abs(mean(pit) - .5), 6 / sqrt(12 * length(pit)),
                label = paste(model, "diagonal", k, "PIT error"))
    }
    lower <- setdiff(index$free, index$diagonal)
    var.lower <- rep(lambda.var, each = case$N * case$q)[lower]
    ratio <- sweep(fit$lambda.samples[, lower, drop = FALSE]^2, 2, var.lower, "/")
    expect_lt(abs(mean(ratio) - 1), .1, label = paste(model, "lower-triangle variance error"))
    expect_equal(fit$lambda.var, lambda.var)
  }
})

test_that("continued sampling and cross-validation preserve loading priors", {
  for (model in c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model)
    case$args$priors$lambda.var <- 4
    case$args$k.fold <- 2
    case$args$k.fold.threads <- 1
    fit <- fit_factor_case(case)
    expect_equal(fit$lambda.var, 4)
    expect_true(all(is.finite(fit$k.fold.deviance)))
    if (case$jsdm) {
      expect_equal(fit$update$priors$lambda.var, 4)
      continued <- updateMCMC(fit, n.samples = 80, n.batch = 4, verbose = FALSE)
      expect_equal(continued$lambda.var, 4)
      expect_equal(continued$update$priors$lambda.var, 4)
    }
  }
})

test_that("automatic loading starts follow their specified priors", {
  set.seed(401)
  draws <- replicate(5000, as.vector(spOccupancy:::.initialFactorLoadings(3, 2, 4)))
  expect_true(all(draws[c(1, 5), ] > 0))
  expect_true(all(draws[4, ] == 0))
  expect_lt(abs(mean(2 * pnorm(draws[c(1, 5), ] / 2) - 1) - .5), .02)
  expect_lt(abs(mean(draws[c(2, 3, 6), ]^2) - 4), .2)
})

test_that("Matern parameter labels follow the native ordering across SVCs", {
  for (model in c("svcMsPGOcc", "svcTMsPGOcc")) {
    case <- factor_model_case(model, cov.model = "matern", n.chains = 1L)
    a <- c(2, 4, 6, 8)
    b <- c(.4, .6, 1.2, 1.5)
    case$args$priors$phi.unif <- list(a, a + .5)
    case$args$priors$nu.unif <- list(b, b + .1)
    case$args$inits$phi <- a + .25
    case$args$inits$nu <- b + .05
    fit <- fit_factor_case(case)
    phi <- fit$theta.samples[, startsWith(colnames(fit$theta.samples), "phi-")]
    nu <- fit$theta.samples[, startsWith(colnames(fit$theta.samples), "nu-")]
    expect_true(all(sweep(phi, 2, a, ">") & sweep(phi, 2, a + .5, "<")))
    expect_true(all(sweep(nu, 2, b, ">") & sweep(nu, 2, b + .1, "<")))
  }
})

test_that("automatic starts preserve disabled SVC rows in every chain", {
  case <- factor_model_case("svcTMsPGOcc", n.chains = 3L)
  case$args$inits <- list(fix = FALSE)
  case$args$svc.by.sp <- list(rep(TRUE, case$N), c(rep(TRUE, case$N - 1L), FALSE))
  case$args$priors$lambda.var <- c(.25, 4)
  fit <- fit_factor_case(case)
  disabled <- case$N * case$q + case$N * seq_len(case$q)
  expect_true(all(fit$lambda.samples[, disabled] == 0))
})

test_that("all multi-species simulators use the specified loading variance", {
  common <- list(J.x = 3, J.y = 3, N = 4, beta = matrix(0, 4, 1),
                 alpha = matrix(0, 4, 1), factor.model = TRUE, n.factors = 2,
                 lambda.var = 4)
  for (model in c("simMsOcc", "simTMsOcc", "simIntMsOcc")) {
    args <- common
    args$n.rep <- rep(2, 9)
    if (model == "simTMsOcc") {
      args$n.time <- rep(2, 9); args$n.rep <- matrix(2, 9, 2); args$trend <- FALSE
    }
    if (model == "simIntMsOcc") {
      args$n.data <- 2; args$N <- c(4, 4); args$J.obs <- c(9, 9)
      args$n.rep <- rep(list(rep(2, 9)), 2)
      args$alpha <- rep(list(matrix(0, 4, 1)), 2)
    }
    set.seed(927)
    values <- replicate(200, as.vector(do.call(get(model), args)$lambda[[1]]))
    diagonal <- values[c(1, 6), ]
    expect_true(all(diagonal > 0))
    expect_lt(abs(mean(2 * pnorm(diagonal / 2) - 1) - .5), .06)
    expect_lt(abs(mean(values[c(2, 3, 4, 7, 8), ]^2) - 4), .6)
    args$lambda.var <- -1
    expect_error(do.call(get(model), args), "positive finite")
  }
})

test_that("loading priors are rejected for non-factor alternatives", {
  case <- factor_model_case("lfJSDM", q = 0L, n.chains = 1L)
  case$args$priors$lambda.var <- 1
  expect_error(fit_factor_case(case), "only available for factor models")
  case <- factor_model_case("sfJSDM", q = 1L, n.chains = 1L)
  case$args$shared.spatial <- TRUE
  case$args$priors$lambda.var <- 1
  expect_error(fit_factor_case(case), "only available for factor models")
})
