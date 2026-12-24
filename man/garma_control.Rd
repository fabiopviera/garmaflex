\name{garma_control}
\alias{garma_control}
\title{Technical Options of the Fit}
\usage{
garma_control(optimizer = c("nlminb", "optim"),
              method = c("BFGS", "Nelder-Mead", "CG"),
              optimizer_control = list(), hessian = TRUE,
              vcov_method = c("auto", "hessian", "opg", "sandwich"),
              score_tol = 0.01, trace = TRUE, trace_every = 25L,
              gradient = c("semianalytic", "numeric"), n_starts = 1L)
}
\arguments{
  \item{optimizer, method}{Optimizer and \code{optim} method, as in
  \code{\link{garma_fit}()}.}
  \item{optimizer_control}{List of controls passed to the optimizer, such as
  \code{list(iter.max = 500)} for \code{nlminb} or \code{list(maxit = 500)} for
  \code{optim}.}
  \item{hessian, vcov_method, score_tol}{Inference options, as in
  \code{\link{garma_fit}()}.}
  \item{trace, trace_every}{Progress of the fit, as in \code{\link{garma_fit}()}.}
  \item{gradient}{\code{"semianalytic"} (default) uses the exact derivative of the
  recursion and a numerical derivative of the density, or \code{score} when the family
  provides it. \code{"numeric"} leaves all derivatives to the optimizer. The old name
  \code{"exact"} means \code{"semianalytic"} and is still accepted, with a warning.
  Nelder-Mead does not use the gradient.}
  \item{n_starts}{Number of starting points, as in \code{\link{garma_fit}()}.}
}
\value{Object of class \code{garma_control}, for the argument \code{control} of
\code{\link{garma_fit}()}.}
\description{
Collects the estimation options in one object, to reuse them in several fits.
}
\seealso{\code{\link{garma_fit}()}.}
\examples{
options_optim <- garma_control(optimizer = "optim", trace = FALSE,
                               optimizer_control = list(maxit = 500))
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 100)) + 10)
fit <- garma_fit(y ~ 1, d, ar_lags = 1, control = options_optim)
coef(fit)
}
\keyword{models}
