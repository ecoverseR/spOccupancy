# Small reproducible inputs shared by factor-model regression tests.
factor_model_case <- function(model, q = 2L, n.samples = 160L, n.chains = 2L,
                              cov.model = "exponential", multiple.svc = TRUE) {
  set.seed(2401)
  N <- 4L
  J <- 20L
  T <- 3L
  coords <- as.matrix(expand.grid(x = seq(0, 1, length.out = 5),
                                y = seq(0, 1, length.out = 4)))
  x <- seq(-1, 1, length.out = J)
  temporal <- model %in% c("stMsPGOcc", "svcTMsPGOcc")
  svc <- model %in% c("svcMsPGOcc", "svcTMsPGOcc")
  jsdm <- model %in% c("lfJSDM", "sfJSDM")
  spatial <- !model %in% c("lfJSDM", "lfMsPGOcc")
  p.svc <- if (svc && multiple.svc) 2L else 1L
  y <- array(0, c(N, J, if (temporal) T else 1L, 3L))
  for (tt in seq_len(dim(y)[3])) {
    z <- matrix(rbinom(N * J, 1, 0.65), N, J)
    for (k in 1:3) y[, , tt, k] <- z * matrix(rbinom(N * J, 1, .75), N, J)
  }
  lambda <- matrix(0.2, N, q)
  lambda[upper.tri(lambda)] <- 0
  diag(lambda) <- seq(0.4, 1.6, length.out = q)
  inits <- list(lambda = if (svc) rep(list(lambda), p.svc) else lambda,
                fix = TRUE)
  data <- list(coords = coords)
  args <- list(data = data, inits = inits, n.factors = q,
               n.burn = n.samples %/% 2L, n.thin = 1L,
               n.chains = n.chains, n.omp.threads = 1L, verbose = FALSE)
  if (jsdm) {
    args$formula <- ~ x
    args$data$y <- apply(y, c(1, 2), max)
    args$data$covs <- data.frame(x = x)
  } else {
    args$occ.formula <- ~ x
    args$det.formula <- ~ 1
    args$data$y <- if (temporal) y else array(y, c(N, J, 3L))
    args$data$occ.covs <- if (temporal) list(x = matrix(x, J, T)) else data.frame(x = x)
  }
  if (spatial) {
    args$n.batch <- n.samples %/% 20L
    args$batch.length <- 20L
    args$n.neighbors <- 3L
    args$cov.model <- cov.model
    args$priors <- list(phi.unif = list(0.5, 10))
    args$tuning <- list(phi = 0.1)
    args$inits$phi <- rep(3, q * p.svc)
    if (cov.model == "matern") {
      args$priors$nu.unif <- list(0.5, 1.5)
      args$tuning$nu <- 0.1
      args$inits$nu <- 1
    }
  } else {
    args$n.samples <- n.samples
  }
  if (svc) args$svc.cols <- seq_len(p.svc)
  if (temporal) args$ar1 <- FALSE
  list(model = model, args = args, N = N, J = J, T = T, q = q,
       p.svc = p.svc, temporal = temporal, svc = svc, jsdm = jsdm)
}

fit_factor_case <- function(case) {
  do.call(get(case$model, asNamespace("spOccupancy")), case$args)
}

factor_loading_indices <- function(N, q, p.svc = 1L) {
  m <- matrix(seq_len(N * q), N, q)
  list(diagonal = unlist(lapply(seq_len(p.svc), function(h) diag(m) + (h - 1L) * N * q)),
       upper = unlist(lapply(seq_len(p.svc), function(h) m[upper.tri(m)] + (h - 1L) * N * q)),
       free = unlist(lapply(seq_len(p.svc), function(h) m[lower.tri(m, diag = TRUE)] + (h - 1L) * N * q)))
}
