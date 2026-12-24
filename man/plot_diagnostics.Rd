\name{plot_diagnostics}
\alias{plot_diagnostics}
\alias{plot.garmaflex}
\alias{plot.garma_diagnostics}
\alias{garma_plot_data}
\alias{garma_pit}
\title{Diagnostic Plots and Their Data}
\usage{
plot_diagnostics(object, ..., type = c("quantile", "cox-snell"), seed = NULL,
                 lag.max = 20L)

\method{plot}{garmaflex}(x, ...)

\method{plot}{garma_diagnostics}(x, which = c("series", "acf", "pacf",
    "histogram", "qq", "pit", "fitted", "acf-squared", "worm"), ...)

garma_plot_data(object, which = c("series", "acf", "pacf", "histogram",
    "qq", "pit", "fitted", "acf-squared", "worm", "half-normal"))

garma_pit(object, seed = NULL, plot = TRUE)
}
\arguments{
  \item{object, x}{Fit returned by \code{\link{garma_fit}()} or, except in
  \code{garma_pit()}, an object from \code{\link{garma_diagnostics}()}.}
  \item{type}{Quantile or Cox-Snell residuals.}
  \item{seed}{Optional seed for randomized residuals. The state of the generator is
  restored.}
  \item{lag.max}{Largest lag of the correlograms.}
  \item{which}{Panels to draw, or the panel whose data are returned. All methods also
  accept \code{"half-normal"}, only for quantile residuals.}
  \item{plot}{If \code{TRUE}, draws the PIT histogram.}
  \item{...}{In \code{plot()} and \code{plot_diagnostics()}, the panels in
  \code{which} and graphical arguments. In \code{plot(fit)}, also \code{type},
  \code{seed} and \code{lag.max}.}
}
\description{
Draw the residual diagnostics of a GARMA model, or return the data behind each plot.
}
\details{
\describe{
  \item{\code{"series"}}{Residuals over time. Look for trends, changes in spread and
  isolated points.}
  \item{\code{"acf"}, \code{"pacf"}}{Bars outside the lines suggest remaining serial
  dependence; about 5\% are expected outside by chance.}
  \item{\code{"histogram"}}{Residuals and the density of the reference distribution.}
  \item{\code{"qq"}}{Points should follow the line. A curve at the ends suggests that
  the tails of the distribution do not fit.}
  \item{\code{"worm"}}{The Q-Q plot minus its line, which makes small departures
  visible. It has no reference bands.}
  \item{\code{"pit"}}{Bars should have similar heights. A U shape suggests a predictive
  distribution that is too narrow; a hump, too wide; a slope, a biased location.}
  \item{\code{"fitted"}}{Residuals against \code{mu}. A pattern suggests a missing term
  or the wrong link.}
  \item{\code{"acf-squared"}}{Correlogram of the squared centered residuals. Bars
  outside the lines suggest changes in dispersion.}
  \item{\code{"half-normal"}}{Q-Q plot of the absolute quantile residuals.}
}

The reference lines are approximate in GARMA models. For bands that account for the
estimation, use \code{\link{garma_envelope}()}.

In discrete and mixed families, compute \code{\link{garma_diagnostics}()} once and pass
its result to these functions, so that all plots use the same residuals.
}
\value{\code{plot()} and \code{plot_diagnostics()} return the diagnostics object
invisibly. \code{garma_plot_data()} returns a data frame, an \code{acf} object or a
\code{histogram} object. \code{garma_pit()} returns a data frame with the time index
and the probabilities.}
\seealso{\code{\link{garma_diagnostics}()}, \code{\link{garma_envelope}()}.}
\examples{
set.seed(2)
d <- data.frame(y = stats::rpois(100, 4))
fit <- garma_fit(y ~ 1, d, family = "PO", trace = FALSE)
check <- garma_diagnostics(fit, seed = 5, plot = FALSE)
plot(check, which = c("pit", "acf", "qq"))
head(garma_plot_data(check, "series"))
head(garma_pit(fit, seed = 5, plot = FALSE))
}
\keyword{hplot}
\keyword{ts}
