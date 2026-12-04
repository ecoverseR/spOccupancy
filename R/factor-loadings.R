# Shared validation for species-by-factor loading matrices. The leading
# n.factors rows identify the factors through zeros above the diagonal and
# positive, estimated diagonal entries.
.validateFactorCount <- function(n.factors, n.species, allow.zero = FALSE) {
  if (!is.numeric(n.factors) || length(n.factors) != 1L ||
      !is.finite(n.factors) || n.factors != floor(n.factors) ||
      n.factors < (if (allow.zero) 0 else 1) || n.factors > n.species) {
    stop("error: n.factors must be an integer between ",
         if (allow.zero) 0 else 1, " and the number of species")
  }
  invisible(NULL)
}

.validateFactorLoadings <- function(lambda, n.species, n.factors,
                                    name = "inits$lambda") {
  if (!is.matrix(lambda) || !is.numeric(lambda) ||
      !identical(dim(lambda), as.integer(c(n.species, n.factors)))) {
    stop("error: ", name, " must be a numeric matrix with dimensions ",
         n.species, " x ", n.factors)
  }
  if (any(!is.finite(lambda))) {
    stop("error: ", name, " must contain only finite values")
  }
  if (any(diag(lambda) <= 0)) {
    stop("error: diagonal of ", name, " must be strictly positive")
  }
  if (any(lambda[upper.tri(lambda)] != 0)) {
    stop("error: upper triangle of ", name, " must be all 0s")
  }
  invisible(NULL)
}

# One centered normal variance per loading matrix. Sign orientation preserves
# this prior and induces a half-normal distribution on each diagonal loading.
.factorLoadingVariance <- function(priors, n.matrices = 1L, enabled = TRUE) {
  if (!"lambda.var" %in% names(priors)) return(rep(1, n.matrices))
  if (!enabled) stop("priors$lambda.var is only available for factor models")
  value <- priors$lambda.var
  if (!is.numeric(value) || !is.null(dim(value)) ||
      !length(value) %in% c(1L, n.matrices) ||
      any(!is.finite(value)) || any(value <= 0)) {
    stop("priors$lambda.var must be a positive finite numeric scalar or a vector of length ",
         n.matrices, " (one variance per loading matrix)")
  }
  rep(as.double(value), length.out = n.matrices)
}

.initialFactorLoadings <- function(n.species, n.factors, variance) {
  lambda <- matrix(rnorm(n.species * n.factors, sd = sqrt(variance)),
                   n.species, n.factors)
  lambda[upper.tri(lambda)] <- 0
  diag(lambda) <- pmax(abs(diag(lambda)), .Machine$double.xmin)
  lambda
}

.validateFactorScores <- function(w, n.factors, n.sites) {
  if (!is.matrix(w) || !is.numeric(w) ||
      !identical(dim(w), as.integer(c(n.factors, n.sites))) ||
      any(!is.finite(w))) {
    stop("error: inits$w must be a finite numeric matrix with dimensions ",
         n.factors, " x ", n.sites, " (factors by spatial locations)")
  }
  invisible(NULL)
}
