\name{garma_select}
\alias{garma_select}
\alias{print.garma_select}
\title{Select the AR and MA Lags}
\usage{
garma_select(formula, data, family = gamlss.dist::NO,
             ar_grid = list(integer(), 1L, 1:2),
             ma_grid = list(integer(), 1L, 1:2),
             criterion = c("AIC", "BIC", "AICc"),
             condition = NULL, refit_best = TRUE, trace = FALSE, ...,
             hessian = TRUE, ar_type = "centered")

\method{print}{garma_select}(x, digits = 3L, ...)
}
\arguments{
  \item{formula, data, family}{Model specification, as in \code{\link{garma_fit}()}.}
  \item{ar_grid, ma_grid}{Lists of lag vectors to compare. All combinations are
  fitted.}
  \item{criterion}{Criterion that ranks the models. AICc is not available with
  splines.}
  \item{condition}{Conditioning period common to all models. The default is the
  largest lag of the two grids.}
  \item{refit_best}{If \code{TRUE}, refits the best eligible model.}
  \item{trace}{Progress of each fit.}
  \item{...}{In \code{garma_select()}, other arguments of \code{\link{garma_fit}()}, such
  as \code{n_starts} or \code{param_formula}. Not used in \code{print()}.}
  \item{hessian}{Computes the inference in the final fit. During the search it is
  computed only in models with splines, which need the effective degrees of freedom.}
  \item{ar_type}{\code{"centered"}, \code{"direct"} or both, to compare the two AR
  specifications.}
  \item{x}{Object returned by \code{garma_select()}.}
  \item{digits}{Number of significant digits.}
}
\description{
Fits all combinations of lags with the same conditioning period, so that the criteria
refer to the same observations, and ranks the models.
}
\details{
A model is \code{eligible} when the optimizer converged, all AR and MA roots are
outside the unit circle (\code{stable}) and the criterion is finite. Eligible models
come first, in increasing order of the criterion; the others remain in the table for
inspection. If the refit of the best model fails these conditions, the next eligible
one is used.

The column \code{max_score} should be close to zero. A warning is given if that of the
selected model is above \code{score_tol}. With both values of \code{ar_type},
models without AR terms are equivalent and appear twice.

The criteria compare the fit, not the forecasts. Use \code{\link{garma_cv}()} for that,
and check the residuals of the selected model.
}
\value{Object of class \code{garma_select} with the ranked \code{table}, the
\code{criterion}, the common \code{condition}, the \code{ar_types} compared and the
refitted model in \code{best}. \code{best} is \code{NULL} if \code{refit_best = FALSE}
or if no model is eligible; in the second case there is a warning.}
\seealso{\code{\link{garma_fit}()}, \code{\link{garma_diagnostics}()},
\code{\link{garma_cv}()}.}
\examples{
set.seed(12)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.6), 120)))
selection <- garma_select(y ~ 1, d, ar_grid = list(integer(), 1L, 1:2),
                          ma_grid = list(integer(), 1L))
selection
coef(selection$best)
}
\keyword{models}
\keyword{ts}
