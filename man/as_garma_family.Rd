\name{as_garma_family}
\alias{as_garma_family}
\title{Adapt a gamlss2 Family}
\usage{
as_garma_family(family, type = NULL, defaults = list(),
                validators = list(), y_valid = NULL,
                lag_transform = NULL, p_left = NULL)
}
\arguments{
  \item{family}{Object of class \code{gamlss2.family}, or its constructor. A
  \code{gamlss.family} object is returned unchanged.}
  \item{type}{\code{"Continuous"}, \code{"Discrete"} or \code{"Mixed"}, if the object
  does not have it.}
  \item{defaults}{Named list of initial values on the scale of the parameters.}
  \item{validators}{Named list of functions that return \code{TRUE} if all values of a
  parameter are valid.}
  \item{y_valid}{Function that returns \code{TRUE} if all responses are in the support.
  The default is the one in the object, if any.}
  \item{lag_transform}{Transformation of the response in the lagged terms, as in
  \code{\link{garma_fit}()}.}
  \item{p_left}{Function \eqn{P(Y < y)}, with arguments \code{y} and the parameters.
  Required in mixed families.}
}
\description{
Converts a family that follows the \code{gamlss2} interface into one that
\code{\link{garma_fit}()} can use, without changing its parameters.
}
\details{
The object needs parameter names that include \code{mu}, a type, the links, and the
functions \code{pdf}, \code{cdf} and \code{random}. The function \code{quantile} is
optional. Links can be names accepted by \code{stats::make.link()} or link objects.

\code{garma_fit()} calls this function when it receives a \code{gamlss2.family} object,
so it is only needed to supply the other arguments, for instance \code{validators} when
the links do not guarantee valid parameters.

Package \code{gamlss2} is not required, and its fitting algorithms are not used. Families
with special structures may not be compatible.
}
\value{Object of class \code{gamlss.family}, for the argument \code{family} of
\code{\link{garma_fit}()}.}
\seealso{\code{\link{garma_family}()}, \code{\link{garma_fit}()}.}
\examples{
# A normal family written with the gamlss2 interface.
normal2 <- structure(
  list(family = "Normal2", names = c("mu", "sigma"), type = "continuous",
       links = c(mu = "identity", sigma = "log"),
       pdf = function(par, y, log = FALSE) stats::dnorm(y, par$mu, par$sigma, log = log),
       cdf = function(par, y) stats::pnorm(y, par$mu, par$sigma),
       random = function(n, par) stats::rnorm(n, par$mu, par$sigma),
       quantile = function(par, p) stats::qnorm(p, par$mu, par$sigma)),
  class = "gamlss2.family"
)
set.seed(1)
d <- data.frame(y = stats::rnorm(100, mean = 5))
fit <- garma_fit(y ~ 1, d, family = as_garma_family(normal2), ar_lags = 1,
                 trace = FALSE)
coef(fit)
}
\keyword{distribution}
\keyword{models}
