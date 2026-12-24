\name{garma_diagnostics}
\alias{garma_diagnostics}
\alias{print.garma_diagnostics}
\title{Residual Diagnostics}
\usage{
garma_diagnostics(object, lags = c(5L, 10L, 15L, 20L), lag.max = 20L,
                  seed = NULL, plot = TRUE,
                  type = c("quantile", "cox-snell"),
                  which = c("series", "acf", "pacf", "histogram", "qq", "pit",
                            "fitted", "acf-squared", "worm"))

\method{print}{garma_diagnostics}(x, digits = 4L, ...)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}.}
  \item{lags}{Lags of the Ljung-Box tests.}
  \item{lag.max}{Largest lag of the correlograms.}
  \item{seed}{Optional seed for the randomized residuals of discrete and mixed
  families.}
  \item{plot}{If \code{TRUE}, draws the panels in \code{which}.}
  \item{type}{Quantile or Cox-Snell residuals.}
  \item{which}{Panels to draw, described in \code{\link{plot_diagnostics}()}.}
  \item{x}{Object returned by \code{garma_diagnostics()}.}
  \item{digits}{Number of significant digits.}
  \item{...}{Not used.}
}
\description{
Computes moments, correlograms and Ljung-Box tests of the conditional residuals, and
stores the data of the diagnostic plots.
}
\details{
In a correct model, quantile residuals are approximately independent standard normal
variables and Cox-Snell residuals are approximately exponential with mean 1. Compare
the moments with \code{reference}, and look for small p-values in the tests:
\itemize{
  \item in \code{ljung_box}, they suggest serial dependence not captured by the model.
  Its degrees of freedom are reduced by the number of AR and MA terms.
  \item in \code{ljung_box_squared}, they suggest changes in dispersion. A regressor in
  another parameter, through \code{param_formula}, may help.
}
Both tests are approximations in GARMA models.

For discrete and mixed families the residuals are random. They are drawn once and
stored, so that all panels agree; try other seeds before drawing conclusions from a
single result.

Probabilities that round to 0 or 1 are moved to the nearest usable value before the
transformation, with a warning. Their number is in \code{clipped}, and many of them
suggest that the tails do not fit.
}
\value{Object of class \code{garma_diagnostics}. Its components include
\code{residuals}, \code{pit}, \code{fitted} and their time \code{index};
\code{moments} and \code{reference}; the tables \code{ljung_box} and
\code{ljung_box_squared}; \code{acf}, \code{pacf} and \code{acf_squared}; the
quantiles in \code{qq}; and \code{clipped}.}
\seealso{\code{\link{plot_diagnostics}()}, \code{\link{garma_envelope}()},
\code{\link{garma_centiles}()}, \link{garmaflex-methods}.}
\examples{
set.seed(12)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.6), 120)))
fit <- garma_fit(y ~ 1, d, ar_lags = 1, trace = FALSE)
check <- garma_diagnostics(fit, plot = FALSE)
check
plot(check, which = c("acf", "qq"))
}
\keyword{models}
\keyword{ts}
