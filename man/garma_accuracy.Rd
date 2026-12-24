\name{garma_accuracy}
\alias{garma_accuracy}
\alias{print.garma_accuracy}
\title{Forecast Accuracy on Test Data}
\usage{
garma_accuracy(object, newdata, level = 0.95, nsim = 2000L, seed = NULL,
               point = c("optimal", "median", "mean"),
               uncertainty = c("none", "parameters", "bootstrap"),
               innovation = c("model", "residual"), nboot = 200L)

\method{print}{garma_accuracy}(x, digits = 4L, ...)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}.}
  \item{newdata}{Observations that immediately follow the series of the fit, with the
  response and the covariates.}
  \item{level}{Level of the prediction interval.}
  \item{nsim}{Number of simulated trajectories.}
  \item{seed}{Optional seed.}
  \item{point}{Point forecast in the MAE and the RMSE. \code{"optimal"} (default) uses the
  median in the MAE and the mean in the RMSE; the other values use the same forecast in
  both.}
  \item{uncertainty, innovation, nboot}{As in \code{\link{predict.garmaflex}()}.}
  \item{x}{Object returned by \code{garma_accuracy()} or \code{\link{garma_cv}()}.}
  \item{digits}{Number of significant digits.}
  \item{...}{Not used.}
}
\value{Object of class \code{garma_accuracy}. \code{forecasts} has one row per step, with
the horizon \code{h}, the observed value, the median, mean and limits of the forecast, and
the scores. \code{overall} has the averages described in the details.}
\description{
Compares forecasts from the end of the series with the values observed later.
}
\details{
The response in \code{newdata} is used only to compute the scores. In all of them except
the coverage, lower is better.
\describe{
  \item{\code{MAE}, \code{RMSE}}{mean absolute error and root mean squared error of the
  point forecast.}
  \item{\code{CRPS}}{continuous ranked probability score, computed from the trajectories.
  It evaluates the whole predictive distribution, in the unit of the response.}
  \item{\code{LogS}}{minus the logarithm of the predictive density or probability at the
  observed value, estimated by the average of the conditional densities of the
  trajectories. It is \code{Inf} outside the support and \code{NA} with
  \code{innovation = "residual"}. In continuous families it depends on the unit of
  measurement.}
  \item{\code{IS}}{interval score. For an interval \eqn{[l, u]} of level
  \eqn{1 - \alpha}, it is
  \eqn{(u - l) + (2 / \alpha)(l - y)_+ + (2 / \alpha)(y - u)_+}.}
  \item{\code{coverage}, \code{width}}{proportion of observations inside the interval,
  which should be close to \code{level}, and mean width of the interval. In discrete
  families the coverage tends to be higher.}
}
When the mean of the family is not finite, the CRPS and the errors based on the mean are
\code{NA}.

If the covariates in \code{newdata} would not be known at the time of the forecast, the
result is too optimistic. A single test period is also weak evidence; prefer
\code{\link{garma_cv}()} to compare models.
}
\seealso{\code{\link{garma_cv}()}, \code{\link{predict.garmaflex}()}.}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
garma_accuracy(fit, d[111:120, , drop = FALSE], nsim = 500, seed = 1)
}
\keyword{models}
\keyword{ts}
