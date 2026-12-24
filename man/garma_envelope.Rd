\name{garma_envelope}
\alias{garma_envelope}
\alias{plot.garma_envelope}
\title{Simulated Envelopes for the Residuals}
\usage{
garma_envelope(object, nsim = 199L, level = 0.95,
               type = c("half-normal", "normal", "both", "exponential"),
               seed = NULL, plot = TRUE, show_out = FALSE,
               residual_type = c("quantile", "cox-snell"))

\method{plot}{garma_envelope}(x, xlab = "Theoretical quantiles",
                                ylab = NULL, main = NULL, ylim = NULL, ...,
                                show_out = isTRUE(x$show_out))
}
\arguments{
  \item{object}{Converged fit returned by \code{\link{garma_fit}()}.}
  \item{nsim}{Number of simulated series, at least 2.}
  \item{level}{Level of the pointwise bands.}
  \item{type}{\code{"half-normal"} uses the absolute residuals, \code{"normal"} keeps
  their sign and \code{"both"} draws the two. \code{"exponential"} is for Cox-Snell
  residuals.}
  \item{seed}{Optional seed. The state of the generator is restored.}
  \item{plot}{If \code{TRUE}, draws the envelope.}
  \item{show_out}{If \code{TRUE}, highlights the points outside the bands and shows how
  many they are.}
  \item{residual_type}{Quantile or Cox-Snell residuals. It is chosen from \code{type}
  when omitted.}
  \item{x}{Object returned by \code{garma_envelope()}.}
  \item{xlab, ylab, main, ylim}{Labels, title and vertical limits.}
  \item{...}{Other arguments of \code{plot()}.}
}
\description{
Compares the ordered residuals with bands obtained by simulating series from the fitted
model and refitting the model to each of them.
}
\details{
Most points should be inside the bands. As the bands are pointwise, some points outside
are expected even in a correct model; many of them, or a systematic pattern, suggest a
poor fit.

Each simulated series keeps the conditioning period, and the refits use the same
specification and smoothing parameters. This takes about as long as \code{nsim} fits
without the Hessian. Refits that fail or do not converge are discarded, with a warning.
}
\value{Object of class \code{garma_envelope}, returned invisibly when it is drawn.
\code{panels} has one data frame per plot, with the theoretical quantiles \code{x}, the
bands \code{lower}, \code{median} and \code{upper}, the ordered \code{residuals} and
their time \code{index}. \code{outside} has the points outside the bands, \code{valid}
the number of simulated series used and \code{failures} the errors of the others.}
\seealso{\code{\link{garma_diagnostics}()}, \code{\link{plot_diagnostics}()}.}
\examples{
set.seed(41)
d <- data.frame(y = stats::rpois(100, 5))
fit <- garma_fit(y ~ 1, d, family = "PO", ar_lags = 1, trace = FALSE)
# Use more simulations in practice.
envelope <- garma_envelope(fit, type = "both", nsim = 9, seed = 123, plot = FALSE)
plot(envelope)
}
\keyword{hplot}
\keyword{ts}
