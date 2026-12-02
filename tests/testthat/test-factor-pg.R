test_that("the factor PG adapter agrees with BayesLogit and analytical moments", {
  # Compile the production adapter into a temporary test DLL, without adding
  # test entry points to the installed package's native API.
  directory <- tempfile("factor-pg-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  root <- testthat::test_path("..", "..")
  file.copy(file.path(root, "src", c("rpg-factor.cpp", "rpg.h")), directory)
  writeLines(c(
    '#define R_NO_REMAP',
    '#include <Rinternals.h>',
    '#include "rpg-factor.cpp"',
    'extern "C" SEXP factorPGProbe(SEXP count, SEXP shape, SEXP tilt) {',
    '  int n = INTEGER(count)[0];',
    '  SEXP out = PROTECT(Rf_allocVector(REALSXP, n));',
    '  GetRNGstate();',
    '  for (int i = 0; i < n; i++) {',
    '    REAL(out)[i] = rpgFactor(INTEGER(shape)[0], REAL(tilt)[0]);',
    '  }',
    '  PutRNGstate();',
    '  UNPROTECT(1);',
    '  return out;',
    '}'), file.path(directory, "probe.cpp"))
  flags <- Sys.getenv("PKG_CPPFLAGS", unset = NA_character_)
  on.exit(if (is.na(flags)) Sys.unsetenv("PKG_CPPFLAGS") else
    Sys.setenv(PKG_CPPFLAGS = flags), add = TRUE)
  Sys.setenv(PKG_CPPFLAGS = paste0('-I', shQuote(system.file("include",
    package = "BayesLogit"))))
  dll <- file.path(directory, paste0("probe", .Platform$dynlib.ext))
  log <- system2(file.path(R.home("bin"), "R"),
    c("CMD", "SHLIB", "-o", shQuote(dll), shQuote(file.path(directory, "probe.cpp"))),
    stdout = TRUE, stderr = TRUE)
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  library <- dyn.load(dll)
  on.exit(dyn.unload(dll), add = TRUE, after = FALSE)
  pointer <- getNativeSymbolInfo("factorPGProbe", library)$address
  draw <- function(n, shape, tilt) .Call(pointer, as.integer(n),
                                        as.integer(shape), as.double(tilt))
  for (shape in c(1, 4, 50)) for (tilt in c(0, 1, -10, 100, 1000)) {
    set.seed(871)
    actual <- draw(1000, shape, tilt)
    seed <- .Random.seed
    set.seed(871)
    expected <- BayesLogit::rpg.devroye(1000, shape, tilt)
    expect_identical(actual, expected)
    expect_identical(.Random.seed, seed)
    expect_true(all(is.finite(actual) & actual > 0))
  }
  set.seed(872)
  seed <- .Random.seed
  expect_identical(draw(10, 0, 1), rep(0, 10))
  expect_identical(.Random.seed, seed)
  for (shape in c(1, 4)) for (tilt in c(0, 2, 20, 1000)) {
    actual <- draw(30000, shape, tilt)
    mean <- if (tilt == 0) shape / 4 else shape * tanh(tilt / 2) / (2 * tilt)
    variance <- if (tilt == 0) shape / 24 else
      shape * (tanh(tilt / 2) - tilt / (cosh(tilt) + 1)) / (2 * tilt^3)
    expect_lt(abs(base::mean(actual) - mean), 6 * sqrt(variance / length(actual)))
    # The Laplace transform checks more than the first moment.
    transformed <- exp(-actual / mean)
    log.cosh <- function(x) abs(x) + log1p(exp(-2 * abs(x))) - log(2)
    expected <- exp(shape * (log.cosh(tilt / 2) -
      log.cosh(sqrt(tilt^2 + 2 / mean) / 2)))
    expect_lt(abs(base::mean(transformed) - expected),
              6 * sd(transformed) / sqrt(length(actual)))
  }
})
