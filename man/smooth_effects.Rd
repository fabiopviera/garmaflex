\name{smooth_effects}
\alias{smooth_effects}
\alias{smooth_summary}
\alias{plot_smooth}
\alias{s}
\title{Spline Terms and Their Effects}
\usage{
smooth_effects(object, term = NULL, newdata = NULL, level = 0.95,
               method = c("selected", "hessian", "sandwich"))

smooth_summary(object)

plot_smooth(object, term = NULL, newdata = NULL, level = .95,
            method = c("selected", "hessian", "sandwich"), ...)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()} with terms \code{s()}.}
  \item{term}{Labels, such as \code{"s(x)"}, or positions of the terms. The default uses
  all.}
  \item{newdata}{Data in which the terms are evaluated. The default uses the data of the
  fit.}
  \item{level}{Level of the pointwise intervals.}
  \item{method}{Covariance matrix: the one selected in the fit, the inverse of the
  penalized Hessian, or the sandwich.}
  \item{...}{Other arguments of \code{plot()}.}
}
\description{
Evaluate, summarize and draw the spline terms of a model. In the formula of
\code{\link{garma_fit}()}, a term is written with the function \code{s()} from \pkg{mgcv},
such as \code{s(x, k = 8, bs = "tp")}; see \code{\link[mgcv]{s}}.
}
\details{
The effects are centered and on the scale of the link. They are the contribution of the
term to the regression predictor, not its total effect on the series: with
\code{ar_type = "direct"}, that contribution also carries over to later times through the
AR terms.

The smoothing parameter is not estimated. Set it with \code{sp} in
\code{\link{garma_fit}()}, for instance by comparing the AIC over a few values. The
intervals are pointwise and treat it as known. They are \code{NA} when the covariance
matrix is not available.

\code{smooth_summary()} gives the dimension of each basis and its approximate effective
degrees of freedom. It does not test the terms.
}
\value{\code{smooth_effects()} returns a data frame with the term, the covariate \code{x},
the \code{estimate}, its standard error \code{se}, the limits \code{lower} and
\code{upper}, and the \code{row} of the data. \code{plot_smooth()} draws one plot per term
and returns the same data frame invisibly. \code{smooth_summary()} returns a data frame
with one row per term.}
\seealso{\code{\link{garma_fit}()}, \code{\link[mgcv]{s}}.}
\examples{
set.seed(1)
d <- data.frame(x = seq(0, 1, length.out = 100))
d$y <- sin(2 * pi * d$x) + stats::rnorm(100, sd = 0.3)
fit <- garma_fit(y ~ s(x, k = 8, bs = "cr"), d, sp = 1, trace = FALSE)
smooth_summary(fit)
head(smooth_effects(fit))
plot_smooth(fit)
}
\keyword{models}
\keyword{smooth}
