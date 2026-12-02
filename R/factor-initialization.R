# Data-based starting values. Pilot penalties stabilize initialization only;
# they do not change any model prior or posterior update.
# The paired SVD/LQ construction follows magComp's factorStarts.R (GPL >= 3).

.factorPilotLogistic <- function(y, X, weights = rep(1, length(y)),
                           precision = rep(.1, ncol(X)), coef = NULL,
                           iterations = 40L) {
  keep <- is.finite(y) & is.finite(weights) & weights > 0
  X <- as.matrix(X)
  stopifnot(nrow(X) == length(y), all(is.finite(X)),
            length(precision) == ncol(X), all(precision > 0))
  if (is.null(coef)) {
    coef <- rep(0, ncol(X))
  }
  objective <- function(b) {
    eta <- drop(X[keep, , drop = FALSE] %*% b)
    sum(weights[keep] * (pmax(eta, 0) + log1p(exp(-abs(eta))) - y[keep] * eta)) +
      sum(precision * b^2) / 2
  }
  for (iteration in seq_len(if (any(keep)) iterations else 0L)) {
    eta <- drop(X %*% coef)
    mu <- plogis(eta)
    weight <- ifelse(keep, weights * pmax(mu * (1 - mu), 1e-7), 0)
    response <- ifelse(keep, weights * (y - mu), 0)
    hessian <- crossprod(X, X * weight) + diag(precision, ncol(X))
    step <- drop(solve(hessian, crossprod(X, response) - precision * coef))
    old <- objective(coef)
    fraction <- 1
    while (fraction > 2^-20 && objective(coef + fraction * step) > old + 1e-10) {
      fraction <- fraction / 2
    }
    coef <- coef + fraction * step
    if (max(abs(fraction * step)) < 1e-7) break
  }
  list(coef = coef, probability = plogis(drop(X %*% coef)))
}

.factorPilotOccupancy <- function(psi, p, y) {
  # Rows are sites, columns visits. Missing visits contribute no likelihood.
  observed <- rowSums(!is.na(y)) > 0
  detected <- rowSums(y == 1, na.rm = TRUE) > 0
  log.miss <- rowSums(ifelse(is.na(y), 0, log1p(-pmin(p, 1 - 1e-12))))
  probability <- plogis(qlogis(pmin(pmax(psi, 1e-12), 1 - 1e-12)) + log.miss)
  probability[detected] <- 1
  probability[!observed] <- psi[!observed]
  probability
}

.factorInitControl <- function(control) {
  defaults <- list(jitter = .05, ridge = .1, group.ridge = 1,
                   em.iterations = 30L, irls.iterations = 40L)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || any(!names(control) %in% names(defaults)) ||
       anyDuplicated(names(control))))) {
    stop("error: init.control must be a named list with entries jitter, ridge, ",
         "group.ridge, em.iterations, or irls.iterations")
  }
  defaults[names(control)] <- control
  for (name in names(defaults)) {
    value <- defaults[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0 || (name != "jitter" && value == 0) ||
        (grepl("iterations", name) && value != floor(value))) {
      stop("error: invalid init.control$", name)
    }
  }
  defaults
}

.factorPilotDesign <- function(X, X.re, control) {
  design <- X
  groups <- integer(0)
  if (!is.null(X.re) && ncol(X.re) > 0) {
    for (j in seq_len(ncol(X.re))) {
      levels <- sort(unique(X.re[, j]))
      design <- cbind(design, outer(X.re[, j], levels, "==") * 1)
      groups <- c(groups, rep(j, length(levels)))
    }
  }
  list(X = design, groups = groups,
       precision = c(rep(control$ridge, ncol(X)),
                     rep(control$group.ridge, length(groups))))
}

.factorDecomposition <- function(surface, q) {
  N <- nrow(surface)
  J <- ncol(surface)
  lambda <- matrix(0, N, q)
  w <- matrix(0, q, J)
  sv <- svd(surface, nu = min(q, N, J), nv = min(q, N, J))
  fallback <- q > min(N, J) || any(sv$d[seq_len(min(q, length(sv$d)))] < 1e-8)
  if (!fallback) {
    lambda <- sweep(sv$u[, seq_len(q), drop = FALSE], 2,
                    sqrt(sv$d[seq_len(q)]), "*")
    w <- sweep(t(sv$v[, seq_len(q), drop = FALSE]), 1,
               sqrt(sv$d[seq_len(q)]), "*")
    anchor <- lambda[seq_len(q), , drop = FALSE]
    fallback <- qr(anchor)$rank < q || qr(t(anchor))$rank < q
  }
  if (!fallback) {
    # A' = Q R implies A Q = R'. Rotate both blocks to preserve lambda %*% w.
    rotation <- qr.Q(qr(t(anchor)))
    lambda <- lambda %*% rotation
    w <- t(rotation) %*% w
    signs <- ifelse(diag(lambda) < 0, -1, 1)
    lambda <- sweep(lambda, 2, signs, "*")
    w <- sweep(w, 1, signs, "*")
    scale <- sqrt(rowMeans(w^2))
    lambda <- sweep(lambda, 2, scale, "*")
    w <- sweep(w, 1, scale, "/")
    lambda[upper.tri(lambda)] <- 0
  } else {
    # A weak anchor block cannot support the rotation. These finite starts
    # satisfy the constraints but need not preserve the truncated SVD surface.
    lambda[,] <- 0
    diag(lambda) <- 1
    w <- surface[seq_len(q), , drop = FALSE]
    if (N > q) {
      lambda[(q + 1):N, ] <- t(solve(tcrossprod(w) + diag(.1, q),
        w %*% t(surface[(q + 1):N, , drop = FALSE])))
    }
  }
  list(lambda = lambda, w = w, fallback = fallback)
}

.factorPilot <- function(y, X, q, X.re, X.det, X.det.re, det.index,
                         grid.index, n.sites, control) {
  N <- dim(y)[1]
  J <- dim(y)[2]
  occupancy <- length(dim(y)) == 3L
  K <- if (occupancy) dim(y)[3] else 1L
  p <- dim(X)[2]
  if (length(dim(X)) == 2L) X <- array(rep(X, N), c(J, p, N))
  occ.design <- .factorPilotDesign(matrix(X[, , 1], J, p), X.re, control)
  beta <- matrix(0, N, ncol(occ.design$X))
  alpha <- NULL
  if (occupancy) {
    det.design <- .factorPilotDesign(X.det, X.det.re, control)
    alpha <- matrix(0, N, ncol(det.design$X))
    # Expand site-level or observed-visit designs to the original visit layout.
    if (is.null(det.index)) {
      det.design$X <- det.design$X[rep(seq_len(J), K), , drop = FALSE]
    } else {
      full <- matrix(0, J * K, ncol(det.design$X))
      full[det.index, ] <- det.design$X
      det.design$X <- full
    }
  }
  conditional <- residual <- matrix(0, N, J)
  for (i in seq_len(N)) {
    design <- occ.design$X
    design[, seq_len(p)] <- matrix(X[, , i], J, p)
    yi <- matrix(if (occupancy) y[i, , , drop = FALSE] else y[i, , drop = FALSE], J, K)
    observed <- rowSums(!is.na(yi)) > 0
    detected <- as.double(rowSums(yi == 1, na.rm = TRUE) > 0)
    fit <- .factorPilotLogistic(detected, design, observed, occ.design$precision,
                                iterations = control$irls.iterations)
    if (occupancy) {
      detection <- .factorPilotLogistic(c(yi), det.design$X, rep(detected, K),
                    det.design$precision, iterations = control$irls.iterations)
      for (iteration in seq_len(control$em.iterations)) {
        gamma <- .factorPilotOccupancy(fit$probability,
                                       matrix(detection$probability, J, K), yi)
        previous <- c(fit$coef, detection$coef)
        fit <- .factorPilotLogistic(gamma, design, observed, occ.design$precision,
                                    fit$coef, control$irls.iterations)
        detection <- .factorPilotLogistic(c(yi), det.design$X, rep(gamma, K),
                      det.design$precision, detection$coef, control$irls.iterations)
        if (max(abs(c(fit$coef, detection$coef) - previous)) < 1e-5) break
      }
      gamma <- .factorPilotOccupancy(fit$probability,
                                     matrix(detection$probability, J, K), yi)
      alpha[i, ] <- detection$coef
    } else {
      gamma <- detected
    }
    beta[i, ] <- fit$coef
    conditional[i, ] <- gamma
    mu <- fit$probability
    working <- pmin(4, pmax(-4, (gamma - mu) / pmax(mu * (1 - mu), .05)))
    if (any(observed)) {
      residual[i, observed] <- qr.resid(qr(design[observed, , drop = FALSE]),
                                        working[observed])
    }
  }
  counts <- tabulate(grid.index, n.sites)
  surface <- matrix(0, N, n.sites)
  used <- sort(unique(grid.index))
  surface[, used] <- t(rowsum(t(residual), grid.index, reorder = TRUE) / counts[used])
  result <- .factorDecomposition(surface, q)
  result$surface <- surface
  result$beta <- beta[, seq_len(p), drop = FALSE]
  result$beta.star <- beta[, -seq_len(p), drop = FALSE]
  result$beta.groups <- occ.design$groups
  result$occupancy <- conditional
  if (occupancy) {
    result$alpha <- alpha[, seq_len(ncol(X.det)), drop = FALSE]
    result$alpha.star <- alpha[, -seq_len(ncol(X.det)), drop = FALSE]
    result$alpha.groups <- det.design$groups
  }
  result
}

.factorJitter <- function(lambda, w, auto.lambda, auto.w, jitter) {
  if (auto.lambda && jitter > 0) {
    lambda[lower.tri(lambda)] <- lambda[lower.tri(lambda)] +
      rnorm(sum(lower.tri(lambda)), sd = jitter)
    diag(lambda) <- diag(lambda) * exp(rnorm(ncol(lambda), sd = jitter))
  }
  if (auto.w && jitter > 0) {
    w <- w + matrix(rnorm(length(w), sd = jitter), nrow(w))
  }
  list(lambda = lambda, w = w)
}

.factorDataInits <- function(inits, y, X, q, X.re = NULL, X.det = NULL,
                             X.det.re = NULL, det.index = NULL,
                             grid.index = seq_len(dim(y)[2]),
                             ord = seq_len(max(grid.index)),
                             site.ord = seq_len(dim(y)[2]),
                             control, independent.betas = FALSE) {
  start <- proc.time()[3]
  N <- dim(y)[1]
  auto.lambda <- !"lambda" %in% names(inits)
  auto.w <- !"w" %in% names(inits)
  if (!auto.lambda) .validateFactorLoadings(inits$lambda, N, q)
  if (!auto.w) .validateFactorScores(inits$w, q, length(ord))
  if (!auto.lambda && !auto.w) {
    return(list(inits = inits, fallback = FALSE, seconds = 0))
  }
  pilot <- .factorPilot(y, X, q, X.re, X.det, X.det.re, det.index,
                        grid.index, length(ord), control)
  lambda <- pilot$lambda
  w <- pilot$w
  if (!auto.lambda) {
    lambda <- inits$lambda
    w <- solve(crossprod(lambda) + diag(control$ridge, q),
               crossprod(lambda, pilot$surface))
  }
  if (!auto.w) {
    w <- inits$w[, ord, drop = FALSE]
    if (qr(t(w))$rank == q) {
      # Row-wise constrained ridge regression; the diagonal is its last entry.
      for (i in seq_len(N)) {
        columns <- seq_len(min(i, q))
        design <- t(w[columns, , drop = FALSE])
        b <- solve(crossprod(design) + diag(control$ridge, length(columns)),
                    crossprod(design, pilot$surface[i, ]))
        if (i <= q && b[i] <= 0) {
          b[i] <- 1e-4
          if (i > 1) {
            free <- design[, -i, drop = FALSE]
            b[-i] <- solve(crossprod(free) + diag(control$ridge, i - 1),
              crossprod(free, pilot$surface[i, ] - design[, i] * b[i]))
          }
        }
        lambda[i, columns] <- b
      }
    } else {
      pilot$fallback <- TRUE
    }
  }
  pair <- .factorJitter(lambda, w, auto.lambda, auto.w, control$jitter)
  generated <- list(lambda = pair$lambda, w = pair$w[, order(ord), drop = FALSE],
                    beta = pilot$beta)
  if (!independent.betas) {
    generated$beta.comm <- colMeans(pilot$beta)
    generated$tau.sq.beta <- pmax(apply(pilot$beta, 2, var), .05)
    generated$tau.sq.beta[!is.finite(generated$tau.sq.beta)] <- .05
  }
  if (ncol(pilot$beta.star) > 0) {
    generated$beta.star <- pilot$beta.star
    generated$sigma.sq.psi <- vapply(sort(unique(pilot$beta.groups)), function(j) {
      max(mean(pilot$beta.star[, pilot$beta.groups == j, drop = FALSE]^2), .01)
    }, numeric(1))
  }
  if (!is.null(X.det)) {
    generated$alpha <- pilot$alpha
    generated$alpha.comm <- colMeans(pilot$alpha)
    generated$tau.sq.alpha <- pmax(apply(pilot$alpha, 2, var), .05)
    generated$tau.sq.alpha[!is.finite(generated$tau.sq.alpha)] <- .05
    generated$z <- matrix(rbinom(length(pilot$occupancy), 1, pilot$occupancy), N)
    generated$z <- generated$z[, order(site.ord), drop = FALSE]
    if (ncol(pilot$alpha.star) > 0) {
      generated$alpha.star <- pilot$alpha.star
      generated$sigma.sq.p <- vapply(sort(unique(pilot$alpha.groups)), function(j) {
        max(mean(pilot$alpha.star[, pilot$alpha.groups == j, drop = FALSE]^2), .01)
      }, numeric(1))
    }
  }
  missing <- setdiff(names(generated), names(inits))
  inits[missing] <- generated[missing]
  list(inits = inits, fallback = pilot$fallback,
       pair = list(lambda = lambda, w = w[, order(ord), drop = FALSE]),
       seconds = unname(proc.time()[3] - start))
}
