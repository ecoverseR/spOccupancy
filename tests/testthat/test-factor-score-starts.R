test_that("score starts require finite factors-by-location matrices", {
  for (w in list(1, matrix('x', 2, 20), matrix(NA_real_, 2, 20),
                 matrix(Inf, 2, 20), matrix(0, 20, 2))) {
    for (model in c('sfJSDM', 'sfMsPGOcc')) {
      case <- factor_model_case(model, n.samples = 40L, n.chains = 1L)
      case$args$inits$w <- w
      expect_error(do.call(get(model), case$args), 'inits\\$w')
    }
  }
})

test_that("explicit zero scores reproduce the default and nonzero starts are used", {
  for (model in c('sfJSDM', 'sfMsPGOcc')) {
    case <- factor_model_case(model, n.samples = 80L, n.chains = 1L)
    set.seed(510)
    zero <- do.call(get(model), case$args)
    case$args$inits$w <- matrix(0, case$q, case$J)
    set.seed(510)
    explicit <- do.call(get(model), case$args)
    expect_identical(zero$lambda.samples, explicit$lambda.samples)
    expect_identical(zero$theta.samples, explicit$theta.samples)
    case$args$inits$w <- matrix(seq(-1, 1, length.out = case$q * case$J), case$q)
    set.seed(510)
    nonzero <- do.call(get(model), case$args)
    expect_false(identical(zero$lambda.samples, nonzero$lambda.samples))
    expect_true(all(is.finite(nonzero$w.samples)))
  }
})

test_that("score columns follow coordinates rather than observations in grid models", {
  case <- factor_model_case('sfMsPGOcc', n.samples = 80L, n.chains = 1L)
  args <- case$args
  args$data$coords <- args$data$coords[1:5, ]
  args$data$grid.index <- rep(1:5, length.out = case$J)
  args$n.neighbors <- 1L
  args$inits$w <- matrix(seq(-1, 1, length.out = 10), 2, 5)
  set.seed(511)
  fit <- do.call(sfMsPGOcc, args)
  permutation <- c(4, 2, 5, 1, 3)
  args$data$coords <- args$data$coords[permutation, ]
  args$data$grid.index <- match(args$data$grid.index, permutation)
  args$inits$w <- args$inits$w[, permutation, drop = FALSE]
  set.seed(511)
  permuted <- do.call(sfMsPGOcc, args)
  expect_identical(fit$lambda.samples, permuted$lambda.samples)
  expect_identical(fit$theta.samples, permuted$theta.samples)
  args$k.fold <- 2L
  args$k.fold.threads <- 1L
  set.seed(511)
  cv <- do.call(sfMsPGOcc, args)
  expect_true(all(is.finite(cv$k.fold.deviance)))
})

test_that("single-factor score matrices are retained during coordinate ordering", {
  for (model in c('sfJSDM', 'sfMsPGOcc')) {
    case <- factor_model_case(model, q = 1L, n.samples = 80L, n.chains = 1L)
    case$args$inits$w <- matrix(seq(-1, 1, length.out = case$J), 1)
    expect_true(all(is.finite(do.call(get(model), case$args)$w.samples)))
  }
})

test_that("supplied loadings are used for chain 1 only and scores for every chain", {
  for (model in c("sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, n.samples = 80L, n.chains = 2L)
    args <- case$args
    args$inits$w <- matrix(seq(-1, 1, length.out = case$q * case$J), case$q)
    args$inits$fix <- FALSE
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
    invisible(do.call(f, args))
    expect_length(calls, 2)
    # Positions are verified against the registered native signatures.
    loading.position <- if (model == "sfJSDM") 18L else 26L
    score.position <- if (model == "sfJSDM") 23L else 66L
    expect_identical(as.double(calls[[1]][[loading.position]]),
                     as.double(args$inits$lambda))
    expect_false(identical(as.double(calls[[1]][[loading.position]]),
                           as.double(calls[[2]][[loading.position]])))
    expect_identical(calls[[1]][[score.position]], calls[[2]][[score.position]])
    # inits$fix = TRUE keeps the supplied loadings for every chain.
    args$inits$fix <- TRUE
    calls <- list()
    invisible(do.call(f, args))
    expect_identical(as.double(calls[[1]][[loading.position]]),
                     as.double(calls[[2]][[loading.position]]))
  }
})

test_that("integer pairs and scalar nuisance starts remain valid native inputs", {
  for (model in c("sfJSDM", "sfMsPGOcc")) {
    case <- factor_model_case(model, n.samples = 80L, n.chains = 2L)
    args <- case$args
    L <- matrix(0L, case$N, case$q)
    diag(L) <- 1L
    args$inits <- list(lambda = L, beta = 0, beta.comm = 0, tau.sq.beta = 1,
                       fix = FALSE)
    # Integer loading starts reach every chain as numeric native arguments.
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
