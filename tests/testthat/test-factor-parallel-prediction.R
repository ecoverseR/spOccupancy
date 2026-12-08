# Identical posterior states make duplicate normal draws directly observable.
# Mixed sampled/unsampled sites check that sampled sites copy their scores, and
# draws must be uncorrelated across new sites and factors (distinct RNG offsets).
test_that('factor prediction draws are distinct and independent of worker count', {
  for (model in c('sfJSDM', 'sfMsPGOcc', 'stMsPGOcc', 'svcMsPGOcc', 'svcTMsPGOcc')) {
    case <- factor_model_case(model, q = 3L, n.samples = 40L, n.chains = 1L)
    fit <- fit_factor_case(case)
    n.draws <- 400L
    for (name in grep('samples$', names(fit), value = TRUE)) {
      x <- fit[[name]]
      if (length(dim(x))) {
        indices <- c(list(x, rep(1L, n.draws)),
                     rep(list(TRUE), length(dim(x)) - 1L), list(drop = FALSE))
        fit[[name]] <- do.call('[', indices)
      }
    }
    fit$n.post <- n.draws
    fit$n.chains <- 1L
    X <- if (case$temporal) fit$X[c(1, 1, 2, 2), , , drop = FALSE] else {
      x <- if (length(dim(fit$X)) == 3L) fit$X[1, , ] else fit$X
      x[c(1, 1, 2, 2), , drop = FALSE]
    }
    args <- list(object = fit, X.0 = X,
      coords.0 = rbind(fit$coords[1, ], c(1.2, 1.2), fit$coords[2, ], c(1.3, 1.3)),
      n.omp.threads = 1L, verbose = FALSE)
    if (case$temporal) args$t.cols <- seq_len(case$T)
    set.seed(149281)
    serial <- do.call(predict, args)
    args$n.omp.threads <- 4L
    set.seed(149281)
    parallel <- withCallingHandlers(do.call(predict, args), warning = function(w) {
      if (grepl('source not compiled with OpenMP support', conditionMessage(w),
                fixed = TRUE)) invokeRestart('muffleWarning')
    })
    for (block in grep('samples$', names(serial), value = TRUE)) {
      expect_equal(parallel[[block]], serial[[block]], tolerance = 1e-10,
                   info = paste(model, block))
    }
    new.draws <- if (case$svc) parallel$w.0.samples[, , c(2, 4), , drop = FALSE] else
      parallel$w.0.samples[, , c(2, 4), drop = FALSE]
    new.draws <- matrix(new.draws, n.draws)
    expect_true(all(apply(new.draws, 2, function(x) !anyDuplicated(x))), info = model)
    # A shared offset reuses one set of normals: columns perfectly correlated.
    r <- cor(new.draws)
    expect_true(all(abs(r[upper.tri(r)]) < 0.5), info = model)
    # Sampled locations must copy their existing scores, not consume a draw.
    observed <- if (case$svc) parallel$w.0.samples[, , c(1, 3), , drop = FALSE] else
      parallel$w.0.samples[, , c(1, 3), drop = FALSE]
    expected <- if (case$svc) fit$w.samples[, , 1:2, , drop = FALSE] else
      fit$w.samples[, , 1:2, drop = FALSE]
    expect_equal(unname(observed), unname(expected), tolerance = 1e-10, info = model)
  }
})

# Shared-spatial Matern prediction must use (sigma.sq, phi, nu) from their own
# theta columns. A fixed posterior state, replicated, gives draws whose mean
# and SD can be checked against the NNGP kriging mean and SD computed in R.
test_that('shared-spatial Matern prediction matches the NNGP kriging distribution', {
  case <- factor_model_case('sfJSDM', q = 1L, n.samples = 40L, n.chains = 1L,
                            cov.model = 'matern')
  case$args$shared.spatial <- TRUE
  case$args$inits$lambda <- NULL
  fit <- suppressMessages(fit_factor_case(case))
  n.draws <- 400L
  # phi and nu far apart, sigma.sq != 1: swapping or dropping any of them
  # changes the kriging SD by far more than the tolerance.
  theta <- c(sigma.sq = 2, phi = 12, nu = 0.8)
  fit$theta.samples <- matrix(theta, n.draws, 3, byrow = TRUE,
                              dimnames = list(NULL, names(theta)))
  for (name in setdiff(grep('samples$', names(fit), value = TRUE), 'theta.samples')) {
    x <- fit[[name]]
    if (length(dim(x))) {
      indices <- c(list(x, rep(1L, n.draws)),
                   rep(list(TRUE), length(dim(x)) - 1L), list(drop = FALSE))
      fit[[name]] <- do.call('[', indices)
    }
  }
  fit$n.post <- n.draws
  fit$n.chains <- 1L
  coords.0 <- rbind(c(0.6, 0.45), c(1.2, 1.2))
  set.seed(3071)
  pred <- predict(fit, X.0 = fit$X[1:2, , drop = FALSE], coords.0 = coords.0,
                  verbose = FALSE)
  matern <- function(d) {
    ifelse(d == 0, 1, (d * theta[['phi']])^theta[['nu']] /
           (2^(theta[['nu']] - 1) * gamma(theta[['nu']])) *
           besselK(d * theta[['phi']], theta[['nu']]))
  }
  nn <- RANN::nn2(fit$coords, coords.0, k = fit$n.neighbors)$nn.idx
  w <- fit$w.samples[1, 1, ]
  for (j in seq_len(nrow(coords.0))) {
    nbrs <- fit$coords[nn[j, ], , drop = FALSE]
    C <- theta[['sigma.sq']] * matern(as.matrix(dist(nbrs)))
    c0 <- theta[['sigma.sq']] * matern(sqrt(colSums((t(nbrs) - coords.0[j, ])^2)))
    b <- solve(C, c0)
    mu <- sum(b * w[nn[j, ]])
    sd.true <- sqrt(theta[['sigma.sq']] - sum(b * c0))
    draws <- pred$w.0.samples[, 1, j]
    expect_lt(abs(mean(draws) - mu), 4 * sd.true / sqrt(n.draws))
    expect_lt(abs(sd(draws) / sd.true - 1), 0.15)
  }
})
