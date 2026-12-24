\name{plot_forecast}
\alias{plot_forecast}
\title{Plot a Forecast}
\usage{
plot_forecast(object, newdata = NULL, h = NULL, ..., last = 60L,
              observed = NULL, xlab = "t", ylab = "y", main = NULL)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}.}
  \item{newdata, h}{Future covariates or number of steps, as in
  \code{\link{predict.garmaflex}()}.}
  \item{...}{Other arguments of \code{\link{predict.garmaflex}()}, such as \code{level},
  \code{seed}, \code{point} and \code{uncertainty}.}
  \item{last}{Number of past observations to show.}
  \item{observed}{Optional observed values in the forecast period.}
  \item{xlab, ylab, main}{Labels and title.}
}
\value{The forecast from \code{\link{predict.garmaflex}()}, invisibly.}
\description{
Draws the end of the series, the point forecast by simulation and the prediction
interval.
}
\seealso{\code{\link{predict.garmaflex}()}, \code{\link{garma_accuracy}()}.}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
plot_forecast(fit, h = 10, nsim = 500, seed = 1, observed = d$y[111:120])
}
\keyword{hplot}
\keyword{ts}
