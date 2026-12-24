\name{garma_family}
\alias{garma_family}
\title{Define a Distribution for garma_fit()}
\usage{
garma_family(name, type = c("Continuous", "Discrete", "Mixed"),
             d, p, r, q = NULL, p_left = NULL,
             mu_link = "identity", extra_links = list(),
             mu_valid = NULL, extra_valid = list(), y_valid = NULL,
             defaults = list(), lag_transform = NULL,
             median = NULL, mean_finite = NULL, score = NULL)
}
\arguments{
  \item{name}{Short name of the distribution.}
  \item{type}{Type of the support: \code{"Continuous"}, \code{"Discrete"} or
  \code{"Mixed"}, that is, continuous with point masses.}
  \item{d}{Density or probability function, \code{d(x, mu, ..., log = FALSE)}.}
  \item{p}{Distribution function, \code{p(q, mu, ...)}.}
  \item{r}{Random generator, \code{r(n, mu, ...)}.}
  \item{q}{Optional quantile function, \code{q(p, mu, ...)}. It is needed for
  \code{\link{garma_centiles}()}, for fitted medians when \code{median} is not given and,
  in families that are not discrete, for forecasts with
  \code{innovation = "residual"}.}
  \item{p_left}{Function \eqn{P(Y < y)}, with the same arguments as \code{p}. Required
  in mixed families, optional in the others.}
  \item{mu_link}{Link of \code{mu}: \code{"identity"}, \code{"log"}, \code{"logit"},
  \code{"probit"}, \code{"cloglog"}, \code{"inverse"}, \code{"sqrt"}, or a list with
  \code{linkfun} and \code{linkinv}.}
  \item{extra_links}{Named list with the links of the other parameters, such as
  \code{list(sigma = "log")}. It must include all of them.}
  \item{mu_valid}{Optional function that returns \code{TRUE} if all values of \code{mu}
  are valid. The default follows from the link.}
  \item{extra_valid}{Optional named list of the same kind of function for the other
  parameters.}
  \item{y_valid}{Optional function that returns \code{TRUE} if all responses are in the
  support.}
  \item{defaults}{Optional named list of initial values on the scale of the parameters.
  Without it, the fit uses the defaults in the arguments of \code{d}, the sample median
  for \code{mu}, or a search for valid values.}
  \item{lag_transform}{Optional transformation of the response in the lagged terms, as in
  \code{\link{garma_fit}()}.}
  \item{median}{Optional function that returns the conditional median from \code{mu} and,
  if needed, from other parameters given by name. With it, point forecasts use the median
  by default.}
  \item{mean_finite}{Optional function that returns \code{TRUE} if the mean is finite. Its
  arguments are the names of the parameters it needs, such as \code{function(nu) nu > 1}.}
  \item{score}{Optional named list of derivatives of the log-density with respect to the
  parameters, on their own scale, such as \code{list(mu = function(y, mu, sigma) ...)}.
  Each function receives \code{y} and the parameters, and returns one value per
  observation. Those that disagree with the numerical derivative are ignored, with a
  warning; missing ones are computed numerically.}
}
\description{
Creates a distribution family for \code{\link{garma_fit}()} from its density,
distribution function and random generator. No derivatives are required.
}
\details{
All functions must accept the parameters by name and be vectorized in \code{x},
\code{q} and \code{mu}. A parameter with regressors, through \code{param_formula}, also
needs functions vectorized in it.

\code{d} should return zero, or \code{-Inf} on the log scale, outside the support.
Check that \code{p} is the distribution function of \code{d}: an error in it does not
affect the estimates, but makes the residuals and intervals wrong.
}
\value{Object of class \code{c("garma_family", "gamlss.family", "family")}, for the
argument \code{family} of \code{\link{garma_fit}()}.}
\seealso{\code{\link{garma_fit}()}, \code{\link{as_garma_family}()},
\code{\link{DLS}()}, \code{\link{dist_unit}}.}
\examples{
# Gamma distribution with mean mu and shape phi.
my_gamma <- garma_family(
  name = "MyGamma",
  type = "Continuous",
  d = function(x, mu, phi, log = FALSE) {
    stats::dgamma(x, shape = phi, rate = phi / mu, log = log)
  },
  p = function(q, mu, phi) stats::pgamma(q, shape = phi, rate = phi / mu),
  q = function(p, mu, phi) stats::qgamma(p, shape = phi, rate = phi / mu),
  r = function(n, mu, phi) stats::rgamma(n, shape = phi, rate = phi / mu),
  mu_link = "log",
  extra_links = list(phi = "log"),
  y_valid = function(y) all(is.finite(y) & y > 0),
  defaults = list(phi = 2)
)
set.seed(1)
d <- data.frame(y = stats::rgamma(120, shape = 4, rate = 1))
fit <- garma_fit(y ~ 1, d, family = my_gamma, ar_lags = 1, trace = FALSE)
coef(fit)

# The same model with the family from gamlss.dist, where phi = 1 / sigma^2.
same <- garma_fit(y ~ 1, d, family = gamlss.dist::GA, ar_lags = 1, trace = FALSE)
c(own = logLik(fit), gamlss = logLik(same))
}
\keyword{distribution}
\keyword{models}
