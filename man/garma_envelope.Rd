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

The residuals of each simulated series are sorted. At each position, the band limits and
the central line are quantiles over the simulated series; the central line is the median,
not the identity line. The \pkg{hnp} package (Moral, Hinde and Demétrio, 2017) builds its
envelopes in the same way, following the idea of Atkinson (1981). Here the series are
simulated from the fitted GARMA recursion, which keeps the serial dependence.

Quantile residuals (Dunn and Smyth, 1996) are compared with the normal or half-normal
distribution, and Cox-Snell residuals (Cox and Snell, 1968) with the exponential
distribution with mean 1.
}
\value{Object of class \code{garma_envelope}, returned invisibly when it is drawn.
\code{panels} has one data frame per plot, with the theoretical quantiles \code{x}, the
bands \code{lower}, \code{median} and \code{upper}, the ordered \code{residuals} and
their time \code{index}. \code{outside} has the points outside the bands, \code{valid}
the number of simulated series used and \code{failures} the errors of the others.}
\references{
Atkinson, A. C. (1981).
Two graphical displays for outlying and influential observations in regression.
\emph{Biometrika}, \bold{68}(1), 13--20.
\href{https://doi.org/10.1093/biomet/68.1.13}{DOI}.

Cox, D. R. and Snell, E. J. (1968).
A general definition of residuals.
\emph{Journal of the Royal Statistical Society, Series B}, \bold{30}(2), 248--265.
\href{https://doi.org/10.1111/j.2517-6161.1968.tb00724.x}{DOI}.

Dunn, P. K. and Smyth, G. K. (1996).
Randomized quantile residuals.
\emph{Journal of Computational and Graphical Statistics}, \bold{5}(3), 236--244.
\href{https://doi.org/10.1080/10618600.1996.10474708}{DOI}.

Moral, R. A., Hinde, J. and Demétrio, C. G. B. (2017).
Half-normal plots and overdispersed models in R: The hnp package.
\emph{Journal of Statistical Software}, \bold{81}(10), 1--23.
\href{https://doi.org/10.18637/jss.v081.i10}{DOI}.
}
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
