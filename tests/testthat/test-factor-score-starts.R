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
    case$args$init.method <- "random"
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
