test_that("the factor decomposition preserves its surface and constraints", {
  set.seed(518)
  surface <- matrix(rnorm(800), 8, 100)
  for (q in c(1, 3, 5)) {
    start <- .factorDecomposition(surface, q)
    sv <- svd(surface)
    target <- sv$u[, seq_len(q), drop = FALSE] %*%
      (sv$d[seq_len(q)] * t(sv$v[, seq_len(q), drop = FALSE]))
    expect_false(start$fallback)
    expect_equal(start$lambda %*% start$w, target, tolerance = 1e-12)
    expect_equal(rowMeans(start$w^2), rep(1, q), tolerance = 1e-12)
    expect_true(all(diag(start$lambda) > 0))
    expect_true(all(start$lambda[upper.tri(start$lambda)] == 0))
  }
  for (surface in list(matrix(0, 8, 10), matrix(1, 8, 2))) {
    start <- .factorDecomposition(surface, 3)
    expect_true(start$fallback)
    expect_true(all(is.finite(start$w)))
    expect_true(all(diag(start$lambda) > 0))
  }
})

test_that("pilot occupancy probabilities handle nondetection and missing visits", {
  y <- rbind(c(0, 0), c(1, 0), c(NA, NA), c(0, NA))
  probability <- .factorPilotOccupancy(rep(.4, 4), matrix(.6, 4, 2), y)
  expect_equal(probability, c(.4 * .4^2 / (.6 + .4 * .4^2), 1, .4,
                              .4 * .4 / (.6 + .4 * .4)))
  expect_error(.factorInitControl(list(unknown = 1)), "init.control")
  expect_error(.factorInitControl(list(jitter = -1)), "jitter")
  expect_error(.factorInitControl(list(em.iterations = 1.5)), "em.iterations")
})

test_that("partial and complete manual starts are preserved", {
  set.seed(519)
  y <- matrix(rbinom(200, 1, .4), 5, 40)
  X <- cbind(1, seq(-1, 1, length.out = 40))
  control <- .factorInitControl(list(jitter = 0))
  original <- .factorDataInits(list(), y, X, 3, control = control)$inits
  L <- original$lambda * 1.5
  W <- original$w * .8
  given.lambda <- .factorDataInits(list(lambda = L), y, X, 3, control = control)$inits
  expect_identical(given.lambda$lambda, L)
  expect_true(all(is.finite(given.lambda$w)))
  given.w <- .factorDataInits(list(w = W), y, X, 3, control = control)$inits
  expect_identical(given.w$w, W)
  expect_true(all(diag(given.w$lambda) > 0))
  both <- list(lambda = L, w = W, beta = 2)
  expect_identical(.factorDataInits(both, y, X, 3, control = control)$inits, both)
  independent <- .factorDataInits(list(beta.comm = 0, tau.sq.beta = 9), y, X, 3,
    control = control, independent.betas = TRUE)$inits
  expect_identical(independent$beta.comm, 0)
  expect_identical(independent$tau.sq.beta, 9)
  expect_true(all(is.finite(.factorDataInits(list(w = matrix(0, 3, 40)), y,
    X, 3, control = control)$inits$lambda)))
})

test_that("public fits initialize omitted blocks and preserve manual starts across chains", {
  for (model in c("sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, n.samples = 80L, n.chains = 2L)
    args <- case$args
    args$inits <- list(phi = 3)
    args$init.control <- list(jitter = 0)
    fit <- do.call(get(model), args)
    init <- fit$initialization
    expect_true(all(c("lambda", "w", "beta") %in% init$automatic))
    expect_true(all(diag(init$inits$lambda) > 0))
    expect_true(any(init$inits$w != 0))
    expect_true(all(is.finite(fit$lambda.samples)))
    expect_true(all(is.finite(fit$theta.samples)))
    if (model == "sfMsPGOcc") {
      detected <- apply(args$data$y, c(1, 2), max) == 1
      expect_true(all(init$inits$z[detected] == 1))
    }
    # Capture the real native calls, retaining ordinary sampling and RNG use.
    calls <- list()
    f <- get(model)
    local <- new.env(parent = environment(f))
    local$.Call <- function(...) {
      x <- list(...)
      if (identical(x[[1]], paste0(model, "NNGP"))) {
        calls[[length(calls) + 1L]] <<- unserialize(serialize(x, NULL))
      }
      do.call(base::.Call, x)
    }
    environment(f) <- local
    args$inits <- init$inits
    args$inits$fix <- FALSE
    invisible(do.call(f, args))
    expect_length(calls, 2)
    # Positions are verified against the registered native signatures.
    loading.position <- if (model == "sfJSDM") 18L else 26L
    score.position <- if (model == "sfJSDM") 23L else 66L
    expect_identical(as.double(calls[[1]][[loading.position]]),
                     as.double(calls[[2]][[loading.position]]))
    expect_identical(calls[[1]][[score.position]], calls[[2]][[score.position]])
  }
})

test_that("grid ordering, missing visits and ordinary random effects work with data starts", {
  case <- factor_model_case("sfMsPGOcc", n.samples = 80L, n.chains = 1L)
  args <- case$args
  args$inits <- list(fix = TRUE)
  args$data$coords <- args$data$coords[1:5, ]
  args$data$grid.index <- rep(1:5, length.out = case$J)
  args$n.neighbors <- 1L
  args$occ.formula <- ~ x + (1 | group)
  args$data$occ.covs$group <- rep(1:4, each = 5)
  args$det.formula <- ~ visit + (1 | observer)
  args$data$det.covs <- list(visit = matrix(rep(1:3, each = case$J), case$J),
    observer = matrix(rep(1:4, length.out = case$J * 3), case$J))
  args$data$y[, c(2, 5), 3] <- NA
  args$data$det.covs$visit[c(2, 5), 3] <- NA
  args$data$det.covs$observer[c(2, 5), 3] <- NA
  set.seed(520)
  fit <- do.call(sfMsPGOcc, args)
  expect_true(all(c("beta.star", "alpha.star") %in% fit$initialization$automatic))
  expect_identical(dim(fit$initialization$inits$w), c(2L, 5L))
  permutation <- c(4, 2, 5, 1, 3)
  args$data$coords <- args$data$coords[permutation, ]
  args$data$grid.index <- match(args$data$grid.index, permutation)
  set.seed(520)
  permuted <- do.call(sfMsPGOcc, args)
  expect_identical(fit$lambda.samples, permuted$lambda.samples)
  args$n.batch <- 40L
  args$n.burn <- 400L
  args$k.fold <- 2L
  args$k.fold.threads <- 1L
  cv <- do.call(sfMsPGOcc, args)
  expect_true(all(is.finite(cv$k.fold.deviance)))
})

test_that("cross-validation pilots see only their training responses", {
  for (model in c("sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, n.samples = 80L, n.chains = 1L)
    args <- case$args
    args$inits <- list(fix = TRUE)
    args$k.fold <- 2L
    args$k.fold.only <- TRUE
    args$k.fold.threads <- 1L
    seen <- list()
    f <- get(model)
    local <- new.env(parent = environment(f))
    pilot <- get(".factorDataInits", environment(f))
    local$.factorDataInits <- function(inits, y, ...) {
      seen[[length(seen) + 1L]] <<- y
      pilot(inits, y, ...)
    }
    # Run the same foreach body locally so the spy can observe both folds.
    local$registerDoParallel <- function(...) foreach::registerDoSEQ()
    environment(f) <- local
    invisible(do.call(f, args))
    expect_length(seen, 3)
    expect_equal(dim(seen[[1]])[2], case$J)
    expect_equal(dim(seen[[2]])[2] + dim(seen[[3]])[2], case$J)
    expect_true(all(vapply(seen[-1], function(y) dim(y)[2] < case$J, logical(1))))
  }
})

test_that("range exclusions and unused grid cells have finite starts", {
  case <- factor_model_case("sfJSDM", q = 1L, n.samples = 80L, n.chains = 1L)
  args <- case$args
  args$inits <- list()
  args$data$range.ind <- matrix(1, case$N, case$J)
  args$data$range.ind[1, 1:4] <- 0
  args$data$y[1, 1:4] <- 0
  args$std.by.sp <- TRUE
  fit <- do.call(sfJSDM, args)
  expect_true(all(is.finite(fit$initialization$inits$w)))
  set.seed(521)
  y <- matrix(rbinom(5 * 20, 1, .4), 5, 20)
  init <- .factorDataInits(list(), y, matrix(1, 20, 1), 3,
    grid.index = rep(c(1, 3, 5, 6), each = 5), ord = 1:6,
    control = .factorInitControl(list(jitter = 0)))
  expect_identical(dim(init$inits$w), c(3L, 6L))
  expect_equal(init$inits$w[, c(2, 4)], matrix(0, 3, 2), tolerance = 1e-12)
})

test_that("integer pairs and scalar nuisance starts remain valid native inputs", {
  for (model in c("sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, n.samples = 80L, n.chains = 2L)
    args <- case$args
    L <- matrix(0L, case$N, case$q)
    diag(L) <- 1L
    args$inits <- list(lambda = L, beta = 0, beta.comm = 0, tau.sq.beta = 1,
                       fix = FALSE)
    # One block supplied: later chains pass numeric native loading arguments.
    fit <- do.call(get(model), args)
    expect_true(all(is.finite(fit$lambda.samples)))
    args$inits <- list(w = matrix(0L, case$q, case$J), fix = FALSE)
    fit <- do.call(get(model), args)
    expect_true(all(is.finite(fit$w.samples)))
    args$inits <- list(lambda = L, w = matrix(0L, case$q, case$J),
                       beta = 0, beta.comm = 0, tau.sq.beta = 1, fix = TRUE)
    if (model == "sfMsPGOcc") {
      args$inits$alpha <- 0
      args$inits$alpha.comm <- 0
      args$inits$tau.sq.alpha <- 1
    }
    args$k.fold <- 2L
    args$k.fold.only <- TRUE
    # Inspect actual native dimensions without relying on noisy small-run CV scores.
    f <- get(model)
    local <- new.env(parent = environment(f))
    local$registerDoParallel <- function(...) foreach::registerDoSEQ()
    calls <- list()
    local$.Call <- function(...) {
      x <- list(...)
      if (identical(x[[1]], paste0(model, "NNGP"))) {
        calls[[length(calls) + 1L]] <<- x
      }
      do.call(base::.Call, x)
    }
    environment(f) <- local
    invisible(do.call(f, args))
    expect_length(calls, 2)
    for (x in calls) {
      beta.position <- if (model == "sfJSDM") 14L else 18L
      expect_length(x[[beta.position]], case$N * 2L)
      score.position <- if (model == "sfJSDM") 23L else 66L
      expect_type(x[[score.position]], "double")
    }
  }
})
