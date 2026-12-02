# Identical posterior states make duplicate normal draws directly observable.
# Mixed sampled/unsampled sites exercise the prediction RNG offset as well.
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
    # Sampled locations must copy their existing scores, not consume a draw.
    observed <- if (case$svc) parallel$w.0.samples[, , c(1, 3), , drop = FALSE] else
      parallel$w.0.samples[, , c(1, 3), drop = FALSE]
    expected <- if (case$svc) fit$w.samples[, , 1:2, , drop = FALSE] else
      fit$w.samples[, , 1:2, drop = FALSE]
    expect_equal(unname(observed), unname(expected), tolerance = 1e-10, info = model)
  }
})
