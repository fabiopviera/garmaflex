\name{garma_centiles}
\alias{garma_centiles}
\title{Conditional Centile Curves}
\usage{
garma_centiles(object, cent = c(5, 25, 50, 75, 95), plot = TRUE,
               xlab = "Time index (t)", ylab = "Response (y)",
               main = NULL, ...)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}. Its family needs a quantile
  function.}
  \item{cent}{Centiles, between 0 and 100.}
  \item{plot}{If \code{TRUE}, draws the series and the curves.}
  \item{xlab, ylab, main}{Labels and title.}
  \item{...}{Other arguments of \code{plot()}.}
}
\description{
Computes centiles of the conditional distribution at each time and compares them with
the observed series.
}
\details{
The calibration table gives the percentage of observations at or below each curve,
which should be close to the nominal centile. In discrete families it tends to be
larger, because of ties.

The curves use the observed past at each time. They describe the fit, not forecasts
from a fixed origin.
}
\value{Object of class \code{garma_centiles}: a list with the time \code{index}, the
\code{response}, the matrix \code{centiles} with one column per curve, and the table
\code{calibration}.}
\seealso{\code{\link{garma_diagnostics}()}, \code{\link{garma_pit}()}.}
\examples{
set.seed(3)
d <- data.frame(y = stats::rgamma(120, shape = 5, scale = 2))
fit <- garma_fit(y ~ 1, d, family = gamlss.dist::GA, ar_lags = 1, trace = FALSE)
garma_centiles(fit)$calibration
}
\keyword{models}
\keyword{ts}
