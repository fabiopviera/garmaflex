\name{garma_update}
\alias{garma_update}
\title{Add New Observations Without Refitting}
\usage{
garma_update(object, newdata)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}.}
  \item{newdata}{Observations that immediately follow the series of the fit, with the
  response and the covariates.}
}
\value{Object of class \code{garmaflex} with the longer series and the updated state.}
\description{
Appends observations to the series and recomputes the state of the model with the same
parameters. The next forecast starts at the new end of the series.
}
\details{
Coefficients, covariance, log-likelihood and number of observations are still those of the
original fit, so \code{AIC()} and \code{summary()} do not describe the longer series;
\code{summary()} tells how many observations were added. Residuals and fitted values
include the new observations.
}
\seealso{\code{\link{garma_cv}()} with \code{refit = FALSE},
\code{\link{predict.garmaflex}()}.}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
updated <- garma_update(fit, d[111:120, , drop = FALSE])
predict(updated, h = 2, nsim = 500, seed = 1)
}
\keyword{models}
\keyword{ts}
