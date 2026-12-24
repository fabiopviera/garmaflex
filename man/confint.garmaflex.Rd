\name{confint.garmaflex}
\alias{confint.garmaflex}
\title{Confidence Intervals for the Coefficients}
\usage{
\method{confint}{garmaflex}(object, parm, level = 0.95,
        method = c("wald", "profile"), ...)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}.}
  \item{parm}{Names or positions of the coefficients. The default uses all.}
  \item{level}{Confidence level.}
  \item{method}{\code{"wald"} (default) uses the estimate and its standard error;
  \code{"profile"} uses the profile of the conditional log-likelihood.}
  \item{...}{Not used.}
}
\value{Matrix with the lower and upper limits. As in \code{coef()}, the other
parameters of the distribution are on the link scale; with a log link, apply
\code{exp()} to the limits. In profile intervals, if some limit is not a regular
crossing of the cutoff, the matrix has the attribute \code{"status"} described below.}
\description{
Computes Wald or profile likelihood intervals.
}
\details{
A profile limit is the value of the parameter at which the log-likelihood, maximized
over the others, is \eqn{\chi^2_{1, level} / 2} below its maximum. The interval can be
asymmetric and does not depend on the covariance matrix, but needs several fits for
each parameter.

The attribute \code{"status"} gives the situation of each limit, always with a
warning:
\itemize{
  \item \code{"cutoff"}: the cutoff was reached.
  \item \code{"boundary"}: the parameter space ends before the cutoff. The limit is
  the boundary.
  \item \code{"not_reached"}: the profile does not reach the cutoff, a sign of weak
  identification. The limit is \code{NA}.
  \item \code{"not_converged"}: a fit needed for the limit did not converge. The limit
  is not reliable.
}

Another warning appears if a higher maximum is found; in that case, refit the model
with \code{n_starts}. The profile does not impose admissible roots and is not
available for models with splines or after \code{\link{garma_update}()}.
}
\seealso{\link{garmaflex-methods}, \code{\link{garma_fit}()}.}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 100)) + 10)
fit <- garma_fit(y ~ 1, d, ar_lags = 1, trace = FALSE)
confint(fit)
confint(fit, "ar1", method = "profile")
}
\keyword{models}
