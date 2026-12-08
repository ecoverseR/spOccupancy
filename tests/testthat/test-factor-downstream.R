# getSVCSamples() at new sites must equal beta + Lambda w.0 for each SVC,
# with beta indexed by the SVC's column of the occupancy design matrix.
expect_svc_samples <- function(fit, pred, svc.cols, N, q, info) {
  svc <- getSVCSamples(fit, pred)
  n.post <- nrow(fit$beta.samples)
  beta <- array(fit$beta.samples, c(n.post, N, ncol(fit$beta.samples) / N))
  lambda <- array(fit$lambda.samples, c(n.post, N, q, length(svc.cols)))
  for (h in seq_along(svc.cols)) {
    expected <- array(NA_real_, dim(svc[[h]]))
    for (s in seq_len(n.post)) {
      expected[s, , ] <- matrix(lambda[s, , , h], N, q) %*%
        pred$w.0.samples[s, , , h] + beta[s, , svc.cols[h]]
    }
    expect_equal(unname(svc[[h]]), expected, tolerance = 1e-12, info = info)
  }
}

test_that("new-location predictions use every estimated loading diagonal", {
  models <- c("lfJSDM", "lfMsPGOcc", "sfJSDM", "sfMsPGOcc",
              "stMsPGOcc", "svcMsPGOcc", "svcTMsPGOcc")
  for (model in models) {
    case <- factor_model_case(model, q = 2L, n.samples = 80L, n.chains = 1L)
    fit <- fit_factor_case(case)
    X.0 <- if (case$temporal) fit$X[1:3, , , drop = FALSE] else {
      X <- if (length(dim(fit$X)) == 3L) fit$X[1, , ] else fit$X
      X[1:3, , drop = FALSE]
    }
    args <- list(object = fit, X.0 = X.0,
                 coords.0 = cbind(c(1.2, 1.3, 1.4), c(1.3, 1.2, 1.4)))
    if (case$temporal) args$t.cols <- seq_len(case$T)
    if (!model %in% c("lfJSDM", "lfMsPGOcc")) args$verbose <- FALSE
    set.seed(7042)
    original <- do.call(predict, args)
    if (case$svc) {
      expect_svc_samples(fit, original, case$args$svc.cols, case$N, case$q, model)
    }
    index <- factor_loading_indices(case$N, case$q, case$p.svc)
    for (h in seq_len(case$p.svc)) for (k in seq_len(case$q)) {
      changed <- fit
      diagonal <- index$diagonal[(h - 1L) * case$q + k]
      changed$lambda.samples[, diagonal] <- changed$lambda.samples[, diagonal] + .5
      args$object <- changed
      set.seed(7042)
      predicted <- do.call(predict, args)
      before <- if (case$temporal) original$psi.0.samples[, , , 1] else
        original$psi.0.samples
      after <- if (case$temporal) predicted$psi.0.samples[, , , 1] else
        predicted$psi.0.samples
      expect_equal(after[, -k, , drop = FALSE], before[, -k, , drop = FALSE],
                   tolerance = 1e-12, info = model)
      expect_true(max(abs(after[, k, ] - before[, k, ])) > 1e-8, info = model)
      if (!is.null(original$w.0.samples)) {
        expect_equal(predicted$w.0.samples, original$w.0.samples,
                     tolerance = 1e-12, info = model)
        scores <- if (case$svc) original$w.0.samples[, k, , h] else
          original$w.0.samples[, k, ]
        covariate <- if (case$svc) {
          if (case$temporal) X.0[, 1, h] else X.0[, h]
        } else rep(1, ncol(scores))
        expected <- .5 * sweep(scores, 2, covariate, "*")
        expect_equal(unname(qlogis(after[, k, ]) - qlogis(before[, k, ])),
                     unname(expected), tolerance = 1e-9, info = model)
        if (case$svc) {
          svc.before <- getSVCSamples(fit, original)
          svc.after <- getSVCSamples(changed, predicted)
          expect_equal(unname(svc.after[[h]][, k, ] - svc.before[[h]][, k, ]),
                       unname(.5 * scores), tolerance = 1e-12, info = model)
        }
      }
    }
  }
})
