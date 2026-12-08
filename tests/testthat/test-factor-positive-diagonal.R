test_that("all factor samplers estimate positive diagonals and retain structural zeros", {
  models <- c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc",
              "stMsPGOcc", "svcMsPGOcc", "svcTMsPGOcc")
  for (model in models) for (q in c(1L, 2L)) {
    case <- factor_model_case(model, q)
    fit <- fit_factor_case(case)
    indx <- factor_loading_indices(case$N, q, case$p.svc)
    d <- fit$lambda.samples[, indx$diagonal, drop = FALSE]
    expect_true(all(is.finite(d) & d > 0), info = model)
    expect_true(all(apply(d, 2, sd) > 0), info = model)
    expect_true(all(fit$lambda.samples[, indx$upper, drop = FALSE] == 0), info = model)
    expect_identical(fit$factor.loadings, "positive-diagonal")
    expect_true(all(is.finite(fit$ESS$lambda[indx$diagonal])), info = model)
    rh <- if (model == "svcTMsPGOcc") fit$rhat$lambda[indx$free] else unlist(fit$rhat$lambda.lower.tri)
    expect_length(rh, length(indx$free))
    expect_true(all(is.finite(rh)), info = model)
    # Independently reconstruct a fitted probability from returned factors,
    # loadings and fixed effects. This detects mismatched factor sign changes.
    L <- array(fit$lambda.samples, c(nrow(d), case$N, q, case$p.svc))
    B <- array(fit$beta.samples, c(nrow(d), case$N, 2L))
    for (s in c(1L, nrow(d))) {
      X <- if (case$temporal) fit$X[, 1, ] else if (length(dim(fit$X)) == 3L) fit$X[1, , ] else fit$X
      eta <- B[s, , ] %*% t(X)
      for (h in seq_len(case$p.svc)) {
        W <- if (case$svc) matrix(fit$w.samples[s, , , h], q, case$J) else matrix(fit$w.samples[s, , ], q, case$J)
        contribution <- matrix(L[s, , , h], case$N, q) %*% W
        eta <- eta + sweep(contribution, 2, if (case$svc) X[, h] else rep(1, case$J), "*")
      }
      psi <- if (case$temporal) fit$psi.samples[s, , , 1] else fit$psi.samples[s, , ]
      expect_equal(unname(plogis(eta)), unname(psi), tolerance = 1e-10, info = model)
    }
    expect_true(all(is.finite(waicOcc(fit))), info = model)
    if (case$svc) {
      svc.samples <- getSVCSamples(fit)
      for (h in seq_len(case$p.svc)) {
        expected <- matrix(L[1, , , h], case$N, q) %*%
          matrix(fit$w.samples[1, , , h], q, case$J) + B[1, , h]
        expect_equal(unname(svc.samples[[h]][1, , ]), unname(expected), tolerance = 1e-10)
      }
    }
    X.0 <- if (case$temporal) fit$X else if (length(dim(fit$X)) == 3L) fit$X[1, , ] else fit$X
    X.0 <- if (case$temporal) abind::abind(X.0, X.0[1, , , drop = FALSE], along = 1) else rbind(X.0, X.0[1, ])
    pred.args <- list(object = fit, X.0 = X.0, coords.0 = rbind(fit$coords, c(1.2, 1.2)))
    if (case$temporal) pred.args$t.cols <- seq_len(case$T)
    if (!model %in% c("lfJSDM", "lfMsPGOcc")) pred.args$verbose <- FALSE
    pred <- do.call(predict, pred.args)
    expect_true(all(is.finite(pred$psi.0.samples)), info = model)
    observed <- if (case$temporal) pred$psi.0.samples[, , seq_len(case$J), , drop = FALSE] else pred$psi.0.samples[, , seq_len(case$J), drop = FALSE]
    expect_equal(unname(observed), unname(fit$psi.samples), tolerance = 1e-10, info = model)
  }
})

test_that("loading validation accepts positive scales and rejects invalid constraints", {
  for (model in c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc",
                  "stMsPGOcc", "svcMsPGOcc", "svcTMsPGOcc")) {
    case <- factor_model_case(model, q = 3L, n.chains = 1L)
    for (bad in c(0, -1, NA_real_, Inf)) {
      invalid <- case
      if (case$svc) invalid$args$inits$lambda[[1]][1, 1] <- bad else invalid$args$inits$lambda[1, 1] <- bad
      expect_error(fit_factor_case(invalid), "positive|finite", info = model)
    }
    invalid <- case
    # Nonzero upper entries must be rejected even if their sum cancels.
    if (case$svc) {
      invalid$args$inits$lambda[[1]][1, 2:3] <- c(1, -1)
    } else invalid$args$inits$lambda[1, 2:3] <- c(1, -1)
    expect_error(fit_factor_case(invalid), "upper triangle", info = model)
    invalid <- case
    invalid$args$n.factors <- case$N + 1L
    expect_error(fit_factor_case(invalid), "n.factors", info = model)
  }
})

test_that("prior-only spatial factors have half-normal diagonals", {
  set.seed(6024)
  case <- factor_model_case("sfJSDM", n.samples = 6000L, n.chains = 1L)
  case$args$data$y[,] <- 0
  case$args$data$range.ind <- matrix(0, case$N, case$J)
  fit <- fit_factor_case(case)
  indx <- factor_loading_indices(case$N, case$q)
  for (k in indx$diagonal) {
    d <- fit$lambda.samples[, k]
    pit <- 2 * pnorm(d) - 1
    expect_lt(abs(mean(pit) - 0.5), 6 / sqrt(12 * length(pit)))
    expect_lt(max(abs(sort(pit) - (seq_along(pit) - .5) / length(pit))), 0.045)
  }
  lower <- setdiff(indx$free, indx$diagonal)
  expect_true(all(abs(colMeans(fit$lambda.samples[, lower])) < 0.1))
  expect_true(all(abs(apply(fit$lambda.samples[, lower], 2, var) - 1) < 0.15))
})

test_that("new JSDM fits can continue and old factor targets require a refit", {
  for (model in c("lfJSDM", "sfJSDM")) {
    case <- factor_model_case(model)
    fit <- fit_factor_case(case)
    old <- fit
    old$factor.loadings <- NULL
    expect_error(updateMCMC(old, n.samples = 80, n.batch = 4, verbose = FALSE), "Refit")
    expect_error(updateMCMC(old, n.samples = 80, n.batch = 4, keep.orig = FALSE, verbose = FALSE), "Refit")
    continued <- updateMCMC(fit, n.samples = 80, n.batch = 4, verbose = FALSE)
    indx <- factor_loading_indices(case$N, case$q)
    expect_true(all(continued$lambda.samples[, indx$diagonal] > 0))
    expect_equal(continued$n.post, fit$n.post + 80)
    expect_length(continued$rhat$lambda.lower.tri, length(indx$free))
  }
})

test_that("shared-spatial sfJSDM fits can be continued with updateMCMC", {
  for (cov.model in c("exponential", "matern")) {
    case <- factor_model_case("sfJSDM", q = 1L, cov.model = cov.model)
    case$args$shared.spatial <- TRUE
    case$args$inits$lambda <- NULL
    fit <- suppressMessages(fit_factor_case(case))
    for (keep.orig in c(TRUE, FALSE)) {
      continued <- updateMCMC(fit, n.samples = 80, n.batch = 4,
                              keep.orig = keep.orig, verbose = FALSE)
      expect_true(continued$shared.spatial, info = cov.model)
      expect_true(all(continued$lambda.samples == 1), info = cov.model)
      expect_identical(colnames(continued$theta.samples),
                       colnames(fit$theta.samples))
      expect_equal(continued$n.post, if (keep.orig) fit$n.post + 80 else 80)
      expect_length(continued$rhat$theta, ncol(fit$theta.samples))
      expect_null(continued$rhat$lambda.lower.tri)
    }
  }
})

test_that("spatial correlation families support estimated diagonal loadings", {
  for (cov.model in c("exponential", "spherical", "gaussian", "matern")) {
    case <- factor_model_case("sfMsPGOcc", cov.model = cov.model, n.chains = 1L)
    fit <- fit_factor_case(case)
    expect_true(all(fit$lambda.samples[, c(1, 6)] > 0))
    expect_true(all(is.finite(fit$theta.samples)))
  }
})

test_that("factor simulation helpers generate half-normal diagonal loadings", {
  set.seed(341)
  common <- list(J.x = 3, J.y = 3, N = 4, beta = matrix(0, 4, 1),
                 alpha = matrix(0, 4, 1), factor.model = TRUE, n.factors = 2)
  for (model in c("simMsOcc", "simTMsOcc", "simIntMsOcc")) {
    args <- common
    args$n.rep <- rep(2, 9)
    if (model == "simTMsOcc") {
      args$n.time <- rep(2, 9)
      args$n.rep <- matrix(2, 9, 2)
      args$trend <- FALSE
    }
    if (model == "simIntMsOcc") {
      args$n.data <- 2
      args$N <- c(4, 4)
      args$J.obs <- c(9, 9)
      args$n.rep <- rep(list(rep(2, 9)), 2)
      args$alpha <- rep(list(matrix(0, 4, 1)), 2)
    }
    d <- replicate(100, {
      sim <- do.call(get(model), args)
      L <- sim$lambda[[1]]
      expect_true(all(L[upper.tri(L)] == 0))
      diag(L)
    })
    expect_true(all(d > 0))
    pit <- 2 * pnorm(d) - 1
    expect_lt(abs(mean(pit) - 0.5), 6 / sqrt(12 * length(pit)))
  }
})

test_that("rank limits and non-factor alternatives retain their intended meaning", {
  for (model in c("lfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, q = 4L, n.chains = 1L)
    fit <- fit_factor_case(case)
    expect_true(all(fit$lambda.samples[, c(1, 6, 11, 16)] > 0))
  }
  case <- factor_model_case("lfJSDM", n.chains = 1L)
  case$args$n.factors <- 0
  case$args$inits$lambda <- NULL
  expect_null(fit_factor_case(case)$lambda.samples)
  case <- factor_model_case("sfJSDM", q = 1L, n.chains = 1L)
  case$args$shared.spatial <- TRUE
  case$args$inits$lambda <- NULL
  fit <- fit_factor_case(case)
  expect_true(all(fit$lambda.samples == 1))
  expect_identical(fit$factor.loadings, "shared")
})

test_that("temporal SVCs respect disabled rows and diagonal prior variance", {
  case <- factor_model_case("svcTMsPGOcc", n.samples = 6000L, n.chains = 1L)
  case$args$svc.by.sp <- list(c(TRUE, TRUE, TRUE, FALSE), rep(TRUE, 4))
  case$args$data$y[] <- 0
  case$args$data$range.ind <- matrix(0, case$N, case$J)
  case$args$priors$lambda.var <- c(0.25, 4)
  fit <- fit_factor_case(case)
  expect_true(all(fit$lambda.samples[, c(4, 8)] == 0))
  indx <- factor_loading_indices(case$N, case$q, case$p.svc)
  d <- fit$lambda.samples[, indx$diagonal]
  scales <- rep(c(0.5, 2), each = case$q)
  for (k in seq_along(scales)) {
    pit <- 2 * pnorm(d[, k] / scales[k]) - 1
    expect_lt(abs(mean(pit) - 0.5), 6 / sqrt(12 * length(pit)))
  }
  case$args$priors$lambda.var <- c(1, 0)
  expect_error(fit_factor_case(case), "positive finite")
})

test_that("cross-validation refits use positive diagonal factor models", {
  for (model in c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, n.chains = 1L)
    case$args$k.fold <- 2
    case$args$k.fold.threads <- 1
    fit <- fit_factor_case(case)
    expect_true(all(is.finite(fit$k.fold.deviance)), info = model)
    expect_true(all(fit$lambda.samples[, c(1, 6)] > 0))
  }
})

# Training folds must map visits to sites through the non-missing visits only.
# The fold fits' native visit-to-site index must count K.fit visits per site.
# A visit-level detection covariate prevents collapsing y to binomial counts,
# which would bypass the visit index.
test_that("sfMsPGOcc cross-validation handles unequal numbers of visits", {
  case <- factor_model_case("sfMsPGOcc", n.chains = 1L)
  case$args$data$y[, 1:10, 3] <- NA
  case$args$data$y[, c(2, 13), 2] <- NA
  effort <- matrix(seq(-1, 1, length.out = case$J * 3), case$J, 3)
  case$args$data$det.covs <- list(effort = effort)
  case$args$det.formula <- ~ effort
  case$args$k.fold <- 2
  case$args$k.fold.threads <- 1
  f <- sfMsPGOcc
  local <- new.env(parent = environment(f))
  local$registerDoParallel <- function(...) foreach::registerDoSEQ()
  calls <- list()
  local$.Call <- function(...) {
    x <- list(...)
    if (identical(x[[1]], "sfMsPGOccNNGP")) calls[[length(calls) + 1L]] <<- x
    do.call(base::.Call, x)
  }
  environment(f) <- local
  fit <- do.call(f, case$args)
  expect_length(fit$k.fold.deviance, case$N)
  expect_true(all(is.finite(fit$k.fold.deviance)))
  # One full fit, then one fit per fold. Positions: 4 X.p, 9 K, 32 z.long.indx.
  expect_length(calls, 3L)
  for (x in calls[-1]) {
    K.fit <- x[[9]]
    z.long.indx <- x[[32]]
    expect_length(z.long.indx, nrow(x[[4]]))
    expect_gt(length(z.long.indx), length(K.fit))
    expect_false(anyNA(z.long.indx))
    expect_equal(tabulate(z.long.indx + 1L, length(K.fit)), as.integer(K.fit))
  }
})

test_that("factor models retain random effects and temporal AR1 support", {
  for (model in c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc",
                  "stMsPGOcc", "svcMsPGOcc", "svcTMsPGOcc")) {
    case <- factor_model_case(model, n.chains = 1L)
    group <- rep(1:5, length.out = case$J)
    if (case$jsdm) {
      case$args$formula <- ~ x + (1 | group)
      case$args$data$covs$group <- group
    } else {
      case$args$occ.formula <- ~ x + (1 | group)
      case$args$data$occ.covs$group <- if (case$temporal) matrix(group, case$J, case$T) else group
      case$args$det.formula <- ~ 1 + (1 | observer)
      case$args$data$det.covs <- list(observer = if (case$temporal) array(rep(1:3, each = case$J * case$T), c(case$J, case$T, 3)) else matrix(rep(1:3, each = case$J), case$J, 3))
    }
    if (case$temporal) {
      case$args$ar1 <- TRUE
      case$args$tuning$rho <- .1
    }
    fit <- fit_factor_case(case)
    indx <- factor_loading_indices(case$N, case$q, case$p.svc)
    expect_true(all(fit$lambda.samples[, indx$diagonal] > 0))
    expect_true(all(is.finite(fit$psi.samples)))
    expect_true(fit$psiRE)
    if (!case$jsdm) expect_true(fit$pRE)
    if (case$temporal) expect_true(fit$ar1)
  }
})

test_that("spatial grid indexing preserves loading-factor products", {
  for (model in c("sfMsPGOcc", "stMsPGOcc", "svcTMsPGOcc")) {
    case <- factor_model_case(model, n.chains = 1L)
    grid.index <- rep(1:10, each = 2)
    case$args$data$coords <- case$args$data$coords[seq_len(10), ]
    case$args$data$grid.index <- grid.index
    fit <- fit_factor_case(case)
    nd <- nrow(fit$lambda.samples)
    L <- array(fit$lambda.samples, c(nd, case$N, case$q, case$p.svc))
    B <- array(fit$beta.samples, c(nd, case$N, 2L))
    X <- if (case$temporal) fit$X[, 1, ] else fit$X
    expect_equal(nrow(X), case$J, info = model)
    eta <- B[nd, , ] %*% t(X)
    for (h in seq_len(case$p.svc)) {
      W <- if (case$svc) matrix(fit$w.samples[nd, , , h], case$q, 10) else matrix(fit$w.samples[nd, , ], case$q, 10)
      contribution <- matrix(L[nd, , , h], case$N, case$q) %*% W[, grid.index]
      eta <- eta + sweep(contribution, 2, if (case$svc) X[, h] else rep(1, case$J), "*")
    }
    psi <- if (case$temporal) fit$psi.samples[nd, , , 1] else fit$psi.samples[nd, , ]
    expect_equal(unname(plogis(eta)), unname(psi), tolerance = 1e-10, info = model)
  }
})

test_that("an uninformative anchor allows both orientations of the informed loadings", {
  case <- factor_model_case("sfJSDM", q = 1L, n.samples = 4000L, n.chains = 1L)
  case$args$data$range.ind <- matrix(1, case$N, case$J)
  case$args$data$range.ind[1, ] <- 0
  case$args$data$y[1, ] <- 0
  case$args$data$y[3, ] <- case$args$data$y[2, ]
  fit <- fit_factor_case(case)
  a <- fit$lambda.samples[, 2]
  # The unidentified sign relative to the unobserved anchor is symmetric.
  expect_gt(mean(a > 0), 0.35)
  expect_lt(mean(a > 0), 0.65)
  expect_true(all(fit$lambda.samples[, 1] > 0))
})

test_that("temporal SVC extraction uses coefficient rather than time dimensions", {
  case <- factor_model_case("svcTMsPGOcc", n.chains = 1L)
  case$args$data$occ.covs$x2 <- case$args$data$occ.covs$x^2
  case$args$data$occ.covs$x3 <- case$args$data$occ.covs$x^3
  case$args$occ.formula <- ~ x + x2 + x3
  case$args$svc.cols <- c(1L, 4L)
  fit <- fit_factor_case(case)
  samples <- getSVCSamples(fit)
  nd <- nrow(fit$lambda.samples)
  L <- array(fit$lambda.samples, c(nd, case$N, case$q, case$p.svc))
  B <- array(fit$beta.samples, c(nd, case$N, 4L))
  for (h in seq_len(case$p.svc)) {
    expected <- L[nd, , , h] %*% fit$w.samples[nd, , , h] +
      B[nd, , case$args$svc.cols[h]]
    expect_equal(unname(samples[[h]][nd, , ]), unname(expected), tolerance = 1e-10)
  }
})

test_that("a single nonspatial factor loading has one convergence diagnostic", {
  for (model in c("lfJSDM", "lfMsPGOcc")) {
    case <- factor_model_case(model, q = 1L)
    y <- case$args$data$y
    case$args$data$y <- if (case$jsdm) y[1, , drop = FALSE] else y[1, , , drop = FALSE]
    case$args$inits$lambda <- matrix(.5, 1, 1)
    fit <- fit_factor_case(case)
    expect_length(fit$rhat$lambda.lower.tri, 1L)
    expect_true(is.finite(fit$rhat$lambda.lower.tri))
    expect_true(all(fit$lambda.samples > 0))
  }
})
