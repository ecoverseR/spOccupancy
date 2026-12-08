\name{svcTMsPGOcc}
\alias{svcTMsPGOcc}
\title{Function for Fitting Multi-Species Multi-Season Spatially-Varying
  Coefficient Occupancy Models}

\description{
  The function \code{svcTMsPGOcc} fits multi-species multi-season
  spatially-varying coefficient occupancy models with species correlations
  (i.e., a spatially-explicit joint species distribution model with imperfect
  detection). We use Polya-Gamma latent variables and a spatial factor modeling
  approach. Models are implemented using a Nearest Neighbor Gaussian Process.
}

\usage{
svcTMsPGOcc(occ.formula, det.formula, data, inits, priors, tuning, 
            svc.cols = 1, cov.model = 'exponential', NNGP = TRUE, 
            n.neighbors = 15, search.type = 'cb', std.by.sp = FALSE, 
            n.factors, svc.by.sp, n.batch, batch.length, 
            accept.rate = 0.43, n.omp.threads = 1, 
            verbose = TRUE, ar1 = FALSE, n.report = 100, 
            n.burn = round(.10 * n.batch * batch.length), n.thin = 1, 
            n.chains = 1, ...)
}

\arguments{

  \item{occ.formula}{a symbolic description of the model to be fit
    for the occurrence portion of the model using R's model syntax. Random
    intercepts are allowed using lme4 syntax (Bates et al. 2015). Only
    right-hand side of formula is specified. See example below.}
  
  \item{det.formula}{a symbolic description of the model to be fit
    for the detection portion of the model using R's model syntax. Only
    right-hand side of formula is specified. See example below. Random 
    intercepts are allowed using lme4 syntax (Bates et al. 2015).}

  \item{data}{a list containing data necessary for model fitting. Valid tags
    are \code{y}, \code{occ.covs}, \code{det.covs}, \code{coords},
    \code{range.ind}, and \code{grid.index}. \code{y} is a four-dimensional
    array with first dimension equal to the number of species, second dimension
    equal to the number of sites, third dimension equal to the number of
    primary time periods, and fourth dimension equal to the maximum number of
    secondary replicates at a given site. \code{occ.covs} is a list of
    variables included in the occurrence portion of the model. Each list
    element is a different occurrence covariate, which can be site level or
    site/primary time period level. Site-level covariates are specified as a
    vector of length \eqn{J}{J} while site/primary time period level covariates
    are specified as a matrix with rows corresponding to sites and columns
    correspond to primary time periods. Similarly, \code{det.covs} is a list of
    variables included in the detection portion of the model, with each list
    element corresponding to an individual variable. In addition to site-level
    and/or site/primary time period-level, detection covariates can also be
    observational-level. Observation-level covariates are specified as a
    three-dimensional array with first dimension corresponding to sites, second
    dimension corresponding to primary time period, and third dimension
    corresponding to replicate. \code{coords} is a matrix of the observation
    coordinates used to estimate the latent spatial factors for each site.
    \code{coords} has two columns for the easting and northing coordinate,
    respectively. Typically, each site in the data set will have its own
    coordinate, such that \code{coords} is a \eqn{J \times 2}{J x 2} matrix and
    \code{grid.index} should not be specified. If you desire to estimate the
    spatial factors at some larger spatial level, e.g., if points fall within
    grid cells and you want to estimate the spatial factors for each grid cell
    instead of each point, \code{coords} can be specified as the coordinate for
    each grid cell. In such a case, \code{grid.index} is an indexing vector of
    length J, where each value of \code{grid.index} indicates the corresponding
    row in \code{coords} that the given site corresponds to. Note that
    \code{spOccupancy} assumes coordinates are specified in a projected
    coordinate system. \code{range.ind} is a matrix with rows corresponding to
    species and columns corresponding to sites, with each element taking value
    1 if that site is within the range of the corresponding species and 0 if it
    is outside of the range. This matrix is not required, but it can be helpful
    to restrict the modeled area for each individual species to be within the
    realistic range of locations for that species when estimating the model
    parameters. This is applicable when auxiliary data sources are available on
    the realistic range of the species.}

  \item{inits}{a list with each tag corresponding to a parameter name.
    Valid tags are \code{alpha.comm}, \code{beta.comm}, \code{beta},
    \code{alpha}, \code{tau.sq.beta}, \code{tau.sq.alpha},
    \code{sigma.sq.psi}, \code{sigma.sq.p}, \code{z},
    \code{phi}, \code{lambda}, \code{nu}, \code{sigma.sq.t}, and
    \code{rho}. \code{nu} is only specified if
    \code{cov.model = "matern"}, \code{sigma.sq.t} and \code{rho} are only
    specified if \code{ar1 = TRUE}, and \code{sigma.sq.psi} and
    \code{sigma.sq.p} are only specified if random effects are included in
    \code{occ.formula} or \code{det.formula}, respectively. The value
    portion of each tag is the parameter's initial value. See \code{priors}
    description for definition of each parameter name. \code{lambda} must
    be a list of \code{length(svc.cols)} \code{N x n.factors} matrices, in
    \code{svc.cols} order, each with a strictly positive diagonal (any
    finite positive values, including 1) and an upper triangle of 0s. Rows
    for species whose spatially-varying coefficient is not estimated (see
    \code{svc.by.sp}) are set to 0. If \code{lambda} is not specified,
    initial loadings are drawn from their prior (see \code{priors}).
    Additionally, the tag \code{fix} can be set to \code{TRUE} to fix the
    starting values across all chains. If \code{fix} is not specified (the
    default), starting values are varied randomly across chains. Setting
    \code{fix = TRUE} only fixes the starting values; it does not hold any
    parameter fixed during sampling.}

  \item{priors}{a list with each tag corresponding to a parameter name.
  Valid tags are \code{lambda.var}, \code{beta.comm.normal},
  \code{alpha.comm.normal}, \code{tau.sq.beta.ig}, \code{tau.sq.alpha.ig},
  \code{sigma.sq.psi.ig}, \code{sigma.sq.p.ig}, \code{phi.unif},
  \code{nu.unif}, \code{sigma.sq.t.ig}, \code{rho.unif},
  \code{independent.betas}, and \code{independent.alphas}.
  Community-level occurrence (\code{beta.comm}) and detection
  (\code{alpha.comm}) regression coefficients are assumed to follow a
  normal distribution. The hyperparameters of the normal distribution
  are passed as a list of length two with the first and second elements
  corresponding to the mean and variance of the normal distribution,
  which are each specified as vectors of length equal to the number of
  coefficients to be estimated or of length one if priors are the same for
  all coefficients. If not specified, prior means are set
  to 0 and prior variances set to 2.72. By default, community-level
  variance parameters for occupancy (\code{tau.sq.beta}) and detection
  (\code{tau.sq.alpha}) are assumed to follow an inverse Gamma
  distribution. The hyperparameters of the inverse gamma distribution are
  passed as a list of length two with the first and second elements
  corresponding to the shape and scale parameters, which are each
  specified as vectors of length equal to the number of coefficients to be
  estimated or a single value if priors are the same for all parameters.
  If not specified, prior shape and scale parameters are set to 0.1.
  If desired, the species-specific occupancy coefficients
  (\code{beta}) and/or detection coefficients (\code{alpha}) can also be
  estimated independently by specifying the tag
  \code{independent.betas = TRUE} and/or \code{independent.alphas = TRUE},
  respectively. If specified, this will not estimate species-specific
  coefficients as random effects from a common-community-level
  distribution, and rather the values of \code{beta.comm}/\code{alpha.comm}
  and \code{tau.sq.beta}/\code{tau.sq.alpha} will be fixed at the
  specified initial values. This is equivalent to specifying a Gaussian,
  independent prior for each of the species-specific effects.
  The spatial factor model fits \code{n.factors} independent
  spatial processes (latent factors), each with variance fixed at 1, for
  each spatially-varying coefficient specified in \code{svc.cols}.
  The spatial decay \code{phi} and smoothness \code{nu} parameters
  for each latent factor are assumed to follow Uniform distributions.
  The hyperparameters of the Uniform are passed as a list with two
  elements, with both elements being vectors of length
  \code{n.factors * length(svc.cols)} corresponding to the lower and
  upper support, respectively, or as a single value if the same value is
  assigned for all factor/SVC combinations. Each spatially-varying
  coefficient has its own \code{N x n.factors} loading matrix. To identify
  the model, the upper triangular elements of each loading matrix are fixed
  at 0 (Christensen and Amemiya 2002) and the diagonal elements are
  estimated and constrained to be strictly positive. The prior variance of
  the loadings is set with \code{lambda.var}, either a single positive
  value used for all loading matrices or a vector of positive values of
  length \code{length(svc.cols)}, with one value per loading matrix in
  \code{svc.cols} order (default 1). Because the latent factors have unit
  variance, \code{lambda.var} controls the prior magnitude of the spatial
  variation in the corresponding coefficient. Within a loading matrix,
  each lower triangular loading has a normal prior with mean 0 and
  variance \code{lambda.var}, and each diagonal loading has the same normal
  prior restricted to \eqn{(0, \infty)}{(0, Inf)}, i.e., a half-normal
  distribution. Note that \code{lambda.var} is the variance of the
  underlying normal distribution; the variance of the half-normal
  distribution is \eqn{\mathrm{lambda.var}(1 - 2/\pi)}{lambda.var * (1 -
  2/pi)}. The first \code{n.factors} species define these constraints for
  every loading matrix, so their order is part of the model specification.
  Placing common species that are readily detected and occur across most
  of the study area (see \code{range.ind}) first generally improves
  convergence and mixing of the loadings; see the factor models vignette
  on the package website for guidance on ordering species.
  \code{sigma.sq.psi} and \code{sigma.sq.p} are the random
  effect variances for any occurrence or
  detection random effects, respectively, and are assumed to follow an
  inverse Gamma distribution. The hyperparameters of the inverse-Gamma
  distribution are passed as a list of length two with first and second
  elements corresponding to the shape and scale parameters, respectively,
  which are each specified as vectors of length equal to the number of
  random intercepts or of length one if priors are the same for all random
  effect variances. If not specified, prior shape and scale parameters are
  set to 0.1. \code{sigma.sq.t} and \code{rho} are the AR(1) variance and
  correlation parameters for the AR(1) zero-mean temporal random effects,
  respectively. \code{sigma.sq.t} is assumed to follow an inverse-Gamma
  distribution, where the hyperparameters are specified as a list of
  length two with the first and second elements corresponding to the shape
  and scale parameters, respectively, which can each be specified as
  vector equal to the number of species in the model or a single value
  if the same prior is used for all species. \code{rho} is assumed to
  follow a uniform distribution, where the hyperparameters are specified
  similarly as a list of length two with the first and second elements
  corresponding to the lower and upper bounds of the uniform prior, which
  can each be specified as vector equal to the number of species in the
  model or a single value if the same prior is used for all species.}

  \item{tuning}{a list with each tag corresponding to a parameter name. Valid
    tags are \code{phi}, \code{nu}, and \code{rho}. The value portion of each
    tag defines the initial variance of the adaptive sampler. We assume the
    initial variance of the adaptive sampler is the same for each species,
    although the adaptive sampler will adjust the tuning variances separately
    for each species. See Roberts and Rosenthal (2009) for details.}

  \item{svc.cols}{a vector indicating the variables whose effects will be
    estimated as spatially-varying coefficients. \code{svc.cols} can be an
    integer vector with values indicating the order of covariates specified in
    the model formula (with 1 being the intercept if specified), or it can be
    specified as a character vector with names corresponding to variable names
    in \code{occ.covs} (for the intercept, use '(Intercept)'). \code{svc.cols}
    default argument of 1 results in a spatial occupancy model analogous to
    \code{sfMsPGOcc} (assuming an intercept is included in the model).}

  \item{cov.model}{a quoted keyword that specifies the covariance
    function used to model the spatial dependence structure among the
    observations.  Supported covariance model key words are:
    \code{"exponential"}, \code{"matern"}, \code{"spherical"}, and
    \code{"gaussian"}.}
  
  \item{NNGP}{if \code{TRUE}, model is fit with an NNGP. If \code{FALSE}, 
    a full Gaussian process is used. See Datta et al. (2016) and 
    Finley et al. (2019) for more information. Only 
    \code{NNGP = TRUE} is currently supported.}
  
  \item{n.neighbors}{number of neighbors used in the NNGP. Only used if
  \code{NNGP = TRUE}. Datta et al. (2016) showed that 15 neighbors is usually
  sufficient, but that as few as 5 neighbors can be adequate for certain data
  sets, which can lead to even greater decreases in run time. We recommend
  starting with 15 neighbors (the default) and if additional gains in
  computation time are desired, subsequently compare the results with a smaller
  number of neighbors using WAIC.}
  
  \item{search.type}{a quoted keyword that specifies the type of nearest
    neighbor search algorithm. Supported method key words are: \code{"cb"} and
    \code{"brute"}. The \code{"cb"} should generally be much
    faster. If locations do not have identical coordinate values on
    the axis used for the nearest neighbor ordering then \code{"cb"} 
    and \code{"brute"} should produce identical neighbor sets. 
    However, if there are identical coordinate values on the axis used 
    for nearest neighbor ordering, then \code{"cb"} and \code{"brute"} 
    might produce different, but equally valid, neighbor sets, 
    e.g., if data are on a grid. }

  \item{std.by.sp}{a logical value indicating whether the covariates are
    standardized separately for each species within the corresponding range for
    each species (\code{TRUE}) or not (\code{FALSE}). Note that if
    \code{range.ind} is specified in \code{data.list}, this will result in the
    covariates being standardized differently for each species based on the
    sites where \code{range.ind == 1} for that given species. If
    \code{range.ind} is not specified and \code{std.by.sp = TRUE}, this will
    simply be equivalent to standardizing the covariates across all locations
    prior to fitting the model. Note that the covariates in \code{occ.formula}
    should still be standardized across all locations. This can be done either
    outside the function, or can be done by specifying \code{scale()} in the
    model formula around the continuous covariates.}

  \item{n.factors}{the number of factors to use in the spatial factor model
    approach. Note this corresponds to the number of factors used for each
    spatially-varying coefficient that is estimated in the model. Typically,
    the number of factors is set to be small (e.g., 4-5) relative to the total
    number of species in the community, which will lead to substantial
    decreases in computation time. However, the value can be anywhere between 1
    and N (the number of species in the community).}

  \item{svc.by.sp}{an optional list with length equal to
    \code{length(svc.cols)}. Each element of the list should be a logical
    vector of length \code{N} (number of species) where each element is TRUE,
    which indicates the SVC should be estimated for that species, or 0, which
    indicates the SVC should be set to 0 and no SVC for that parameter will be
    estimated. Note the first \code{n.factors} species for every
    spatially-varying coefficient must be set to \code{TRUE}. By default, SVCs
    are modeled for all species.}

  \item{n.batch}{the number of MCMC batches in each chain to run for the
    Adaptive MCMC sampler. See Roberts and Rosenthal (2009) for details.}
  
  \item{batch.length}{the length of each MCMC batch to run for the Adaptive 
    MCMC sampler. See Roberts and Rosenthal (2009) for details.}
  
  \item{accept.rate}{target acceptance rate for Adaptive MCMC. Default is 
    0.43. See Roberts and Rosenthal (2009) for details.}
  
  \item{n.omp.threads}{a positive integer indicating the number of OpenMP
    threads to use within each chain. The package must be compiled with
    OpenMP support. The BLAS/LAPACK linked to R must support concurrent
    calls from multiple threads; restricting BLAS to one thread does not by
    itself ensure this. See the parallel computing details in
    \code{\link{spOccupancy}}. Benchmark thread counts on your system;
    additional threads need not be faster.}

  \item{verbose}{if \code{TRUE}, messages about data preparation, 
    model specification, and progress of the sampler are printed to the screen. 
    Otherwise, no messages are printed.}

  \item{ar1}{logical value indicating whether to include an AR(1) zero-mean
    temporal random effect in the model. If \code{FALSE}, the model is
    fit without an AR(1) temporal autocovariance structure. If \code{TRUE},
    an AR(1) random effect is included in the model to account for temporal
    autocorrelation across the primary time periods.}
 
  \item{n.report}{the interval to report Metropolis sampler acceptance and
    MCMC progress. Note this is specified in terms of batches and not overall
    samples for spatial models.}

  \item{n.burn}{the number of samples out of the total \code{n.samples} to
    discard as burn-in for each chain. By default, the first 10\% of samples is
    discarded.}
  
  \item{n.thin}{the thinning interval for collection of MCMC samples. The
    thinning occurs after the \code{n.burn} samples are discarded. Default 
    value is set to 1.}

  \item{n.chains}{the number of chains to run in sequence.}

  \item{...}{currently no additional arguments}
}

\note{
 Some of the underlying code used for generating random numbers from the
 Polya-Gamma distribution is taken from the \pkg{pgdraw} package written
 by Daniel F. Schmidt and Enes Makalic. Their code implements Algorithm
 6 in PhD thesis of Jesse Bennett Windle (2013)
 \url{https://repositories.lib.utexas.edu/handle/2152/21842}.
}

\references{
  Doser, J. W., Finley, A. O., Saunders, S. P., Kery, M., Weed, A. S., &
  Zipkin, E. F. (2024A). Modeling complex species-environment
  relationships through spatially-varying coefficient occupancy models.
  Journal of Agricultural, Biological and Environmental Statistics.
  \doi{10.1007/s13253-023-00595-6}.

  Doser, J. W., Kery, M., Saunders, S. P., Finley, A. O., Bateman, B. L.,
  Grand, J., Reault, S., Weed, A. S., & Zipkin, E. F. (2024B). Guidelines
  for the use of spatially varying coefficients in species distribution
  models. Global Ecology and Biogeography, 33(4), e13814.
  \doi{10.1111/geb.13814}.

  Datta, A., S. Banerjee, A.O. Finley, and A.E. Gelfand. (2016)
  Hierarchical Nearest-Neighbor Gaussian process models for large
  geostatistical datasets. \emph{Journal of the American Statistical
    Association}, \doi{10.1080/01621459.2015.1044091}.

  Finley, A.O., A. Datta, B.D. Cook, D.C. Morton, H.E. Andersen, and
  S. Banerjee. (2019) Efficient algorithms for Bayesian Nearest Neighbor
  Gaussian Processes. \emph{Journal of Computational and Graphical
    Statistics}, \doi{10.1080/10618600.2018.1537924}.

  Polson, N.G., J.G. Scott, and J. Windle. (2013) Bayesian Inference for
  Logistic Models Using Polya-Gamma Latent Variables.
  \emph{Journal of the American Statistical Association}, 108:1339-1349.

  Roberts, G.O. and Rosenthal J.S. (2009) Examples  of adaptive MCMC.
  \emph{Journal of Computational and Graphical Statistics}, 18(2):349-367.

  Bates, Douglas, Martin Maechler, Ben Bolker, Steve Walker (2015).
  Fitting Linear Mixed-Effects Models Using lme4. Journal of
  Statistical Software, 67(1), 1-48. \doi{10.18637/jss.v067.i01}.

  Christensen, W. F., and Amemiya, Y. (2002). Latent variable analysis
  of multivariate spatial data. \emph{Journal of the American Statistical
  Association}, 97(457), 302-317.

}

\author{
  Jeffrey W. Doser \email{jwdoser@ncsu.edu}, \cr
  Andrew O. Finley \email{finleya@msu.edu}
}

\value{
  An object of class \code{svcTMsPGOcc} that is a list comprised of: 

  \item{beta.comm.samples}{a \code{coda} object of posterior samples
    for the community level occurrence regression coefficients.}
  
  \item{alpha.comm.samples}{a \code{coda} object of posterior samples
    for the community level detection regression coefficients.}

  \item{tau.sq.beta.samples}{a \code{coda} object of posterior samples
    for the occurrence community variance parameters.}

  \item{tau.sq.alpha.samples}{a \code{coda} object of posterior samples
    for the detection community variance parameters.}

  \item{beta.samples}{a \code{coda} object of posterior samples
    for the species level occurrence regression coefficients.}

  \item{alpha.samples}{a \code{coda} object of posterior samples
    for the species level detection regression coefficients.}

  \item{theta.samples}{a \code{coda} object of posterior samples
    for the spatial decay parameters (and smoothness parameters if
    \code{cov.model = "matern"}) of each latent factor within each
    spatially-varying coefficient, and the temporal autocorrelation
    parameters for each species when \code{ar1 = TRUE}. Columns contain all
    \code{phi} parameters (factors within spatially-varying coefficients),
    followed by all \code{nu} parameters in the same order, followed by the
    \code{sigma.sq.t} and then the \code{rho} parameters for each species.}

  \item{factor.loadings}{the loading parameterization,
    \code{"positive-diagonal"}. Not present in fits from spOccupancy 0.8.2
    or earlier, in which the diagonal loadings were fixed at 1.}

  \item{lambda.var}{the prior variance of the loadings for each
    spatially-varying coefficient (the variance of the underlying normal
    distribution), in \code{svc.cols} order.}

  \item{lambda.samples}{a \code{coda} object of posterior samples
    for the latent spatial factor loadings for each spatially-varying
    coefficient, including the estimated diagonal elements.}

  \item{z.samples}{a four-dimensional array of posterior samples for
    the latent occurrence values for each species. Dimensions correspond to 
    MCMC sample, species, site, and primary time period.}

  \item{psi.samples}{a four-dimensional array of posterior samples for the
    latent occupancy probability values for each species. Dimensions correspond
    to MCMC sample, species, site, and primary time period.}

  \item{w.samples}{a four-dimensional array of posterior samples for 
    the latent spatial random effects for each spatial factor within each 
    spatially-varying coefficient. Dimensions correspond to MCMC sample, 
    factor, site, and spatially-varying coefficient.}

  \item{sigma.sq.psi.samples}{a \code{coda} object of posterior samples
    for variances of random intercepts included in the occurrence portion
    of the model. Only included if random intercepts are specified in 
    \code{occ.formula}.}

  \item{sigma.sq.p.samples}{a \code{coda} object of posterior samples
    for variances of random intercepts included in the detection portion 
    of the model. Only included if random intercepts are specified in 
    \code{det.formula}.}

  \item{beta.star.samples}{a \code{coda} object of posterior samples
    for the occurrence random effects. Only included if random intercepts
    are specified in \code{occ.formula}.}

  \item{alpha.star.samples}{a \code{coda} object of posterior samples
    for the detection random effects. Only included if random intercepts 
    are specified in \code{det.formula}.}

  \item{like.samples}{a four-dimensional array of posterior samples
    for the likelihood value used for calculating WAIC. Dimensions correspond 
    to MCMC sample, species, site, and time period.}

  \item{rhat}{a list of Gelman-Rubin diagnostic values for some of the model
    parameters.}

  \item{ESS}{a list of effective sample sizes for some of the model parameters.}

  \item{run.time}{MCMC sampler execution time reported using
    \code{proc.time()}.}

  The return object will include additional objects used for 
  subsequent prediction and/or model fit evaluation. Note that detection 
  probability estimated values are not included in the model object, but can
  be extracted using \code{fitted()}.
}

\examples{
# Simulate Data -----------------------------------------------------------
set.seed(500)
J.x <- 8
J.y <- 8
J <- J.x * J.y
# Years sampled
n.time <- sample(3:10, J, replace = TRUE)
# n.time <- rep(10, J)
n.time.max <- max(n.time)
# Replicates
n.rep <- matrix(NA, J, max(n.time))
for (j in 1:J) {
  n.rep[j, 1:n.time[j]] <- sample(2:4, n.time[j], replace = TRUE)
}
N <- 7
# Community-level covariate effects
# Occurrence
beta.mean <- c(-3, -0.2, 0.5)
trend <- FALSE
sp.only <- 0
p.occ <- length(beta.mean)
tau.sq.beta <- c(0.6, 1.5, 1.4)
# Detection
alpha.mean <- c(0, 1.2, -1.5)
tau.sq.alpha <- c(1, 0.5, 2.3)
p.det <- length(alpha.mean)
# Random effects
psi.RE <- list()
p.RE <- list()
# Draw species-level effects from community means.
beta <- matrix(NA, nrow = N, ncol = p.occ)
alpha <- matrix(NA, nrow = N, ncol = p.det)
for (i in 1:p.occ) {
  beta[, i] <- rnorm(N, beta.mean[i], sqrt(tau.sq.beta[i]))
}
for (i in 1:p.det) {
  alpha[, i] <- rnorm(N, alpha.mean[i], sqrt(tau.sq.alpha[i]))
}
sp <- TRUE
svc.cols <- c(1, 2)
p.svc <- length(svc.cols)
n.factors <- 3
phi <- runif(p.svc * n.factors, 3 / .9, 3 / .3)
factor.model <- TRUE
cov.model <- 'exponential'

dat <- simTMsOcc(J.x = J.x, J.y = J.y, n.time = n.time, n.rep = n.rep, N = N,
                 beta = beta, alpha = alpha, sp.only = sp.only, trend = trend,
                 psi.RE = psi.RE, p.RE = p.RE, factor.model = factor.model,
                 svc.cols = svc.cols, n.factors = n.factors, phi = phi, sp = sp,
                 cov.model = cov.model)

y <- dat$y
X <- dat$X
X.p <- dat$X.p
coords <- dat$coords
X.re <- dat$X.re
X.p.re <- dat$X.p.re

occ.covs <- list(occ.cov.1 = X[, , 2],
                 occ.cov.2 = X[, , 3])
det.covs <- list(det.cov.1 = X.p[, , , 2],
                 det.cov.2 = X.p[, , , 3])

data.list <- list(y = y, occ.covs = occ.covs,
                  det.covs = det.covs,
                  coords = coords)
# Priors
prior.list <- list(beta.comm.normal = list(mean = 0, var = 2.72),
                   alpha.comm.normal = list(mean = 0, var = 2.72),
                   tau.sq.beta.ig = list(a = 0.1, b = 0.1),
                   tau.sq.alpha.ig = list(a = 0.1, b = 0.1),
                   phi.unif = list(a = 3 / .9, b = 3 / .1))
z.init <- apply(y, c(1, 2, 3), function(a) as.numeric(sum(a, na.rm = TRUE) > 0))
inits.list <- list(alpha.comm = 0, beta.comm = 0, beta = 0,
                   alpha = 0, tau.sq.beta = 1, tau.sq.alpha = 1,
                   phi = 3 / .5, z = z.init)
# Tuning
tuning.list <- list(phi = 1)

# Number of batches
n.batch <- 5
# Batch length
batch.length <- 25
n.burn <- 25
n.thin <- 1
n.samples <- n.batch * batch.length

# Note that this is just a test case and more iterations/chains may need to 
# be run to ensure convergence.
out <- svcTMsPGOcc(occ.formula = ~ occ.cov.1 + occ.cov.2,
                   det.formula = ~ det.cov.1 + det.cov.2,
                   data = data.list,
                   inits = inits.list,
                   n.batch = n.batch,
                   batch.length = batch.length,
                   accept.rate = 0.43,
                   NNGP = TRUE,
                   n.neighbors = 5,
                   n.factors = n.factors,
                   svc.cols = svc.cols,
                   cov.model = 'exponential',
                   priors = prior.list,
                   tuning = tuning.list,
                   n.omp.threads = 1,
                   verbose = TRUE,
                   n.report = 1,
                   n.burn = n.burn,
                   n.thin = n.thin,
                   n.chains = 1)

summary(out)
}
