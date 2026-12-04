# Distinct bounds exercise workspace sizes beyond the first factor and SVC.
# The validation directory includes a Valgrind reproducer of the old overflow.
test_that('spatial factor models handle heterogeneous Matern workspace sizes', {
  for (model in c('sfJSDM', 'sfMsPGOcc', 'stMsPGOcc', 'svcMsPGOcc', 'svcTMsPGOcc')) {
    case <- factor_model_case(model, q = 3L, n.samples = 40L, n.chains = 1L,
                              cov.model = 'matern')
    upper <- if (case$svc) c(.9, 1.9, 2.9, 3.9, 4.9, 5.9) else c(.9, 1.9, 2.9)
    case$args$priors$nu.unif <- list(rep(.2, length(upper)), upper)
    case$args$inits$nu <- upper - .2
    case$args$n.omp.threads <- 4L
    set.seed(5714)
    fit <- withCallingHandlers(fit_factor_case(case), warning = function(w) {
      # Builds without OpenMP still exercise heterogeneous workspace sizes.
      if (grepl('source not compiled with OpenMP support', conditionMessage(w),
                fixed = TRUE)) invokeRestart('muffleWarning')
    })
    expect_true(all(is.finite(fit$lambda.samples)), info = model)
    expect_true(all(is.finite(fit$theta.samples)), info = model)
    case$args$n.omp.threads <- 1L
    set.seed(5714)
    reference <- fit_factor_case(case)
    for (block in c('lambda.samples', 'theta.samples', 'w.samples')) {
      expect_equal(fit[[block]], reference[[block]], tolerance = 1e-8,
                   info = paste(model, block, 'serial/parallel agreement'))
    }
  }
})
