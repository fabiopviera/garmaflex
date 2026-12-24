\name{garma_cv}
\alias{garma_cv}
\title{Rolling-Origin Forecast Evaluation}
\usage{
garma_cv(formula, data, ..., initial, h = 1L, step = 1L,
         window = c("expanding", "sliding"), level = 0.95,
         nsim = 2000L, seed = NULL, hessian = FALSE, trace = FALSE,
         point = c("optimal", "median", "mean"), refit = TRUE,
         uncertainty = c("none", "parameters", "bootstrap"),
         innovation = c("model", "residual"), nboot = 200L)
}
\arguments{
  \item{formula}{Model formula.}
  \item{data}{Data frame in time order.}
  \item{...}{Other arguments of \code{\link{garma_fit}()}, such as \code{family},
  \code{ar_lags}, \code{ma_lags} and \code{param_formula}.}
  \item{initial}{Number of observations in the first fit.}
  \item{h}{Number of steps forecast from each origin.}
  \item{step}{Number of observations between origins.}
  \item{window}{\code{"expanding"} uses all the past; \code{"sliding"} always uses the last
  \code{initial} observations.}
  \item{level}{Level of the prediction interval.}
  \item{nsim}{Number of simulated trajectories per origin.}
  \item{seed}{Optional seed.}
  \item{hessian, trace}{Passed to the fits. The Hessian is only needed with
  \code{uncertainty = "parameters"}, which changes its default to \code{TRUE}.}
  \item{point}{Point forecast in the MAE and the RMSE, as in
  \code{\link{garma_accuracy}()}.}
  \item{refit}{With \code{FALSE}, the model is fitted once, to the first \code{initial}
  observations, and only its state is updated at the other origins. It requires
  \code{window = "expanding"} and does not accept \code{uncertainty = "bootstrap"}.}
  \item{uncertainty, innovation, nboot}{As in \code{\link{predict.garmaflex}()}.}
}
\value{Object of class \code{garma_accuracy}, as in \code{\link{garma_accuracy}()}, with
the additional components \code{by_horizon}, the averages at each step; \code{origins},
those used; and \code{failures}, the origins without a forecast and the reason.}
\description{
Fits the model up to an origin, forecasts \code{h} steps, moves the origin and repeats.
}
\details{
Origins whose fit fails or does not converge are left out of the averages, with a warning.
When comparing models, check that all of them used the same origins.

With \code{step} smaller than \code{h}, the forecast periods overlap and the errors at
different origins are not independent. Small differences between models may then be due to
chance.

The covariates of each forecast period are taken from \code{data}, as if they were known
at the origin.
}
\seealso{\code{\link{garma_accuracy}()}, \code{\link{garma_update}()},
\code{\link{garma_select}()}.}
\examples{
set.seed(1)
d <- data.frame(y = stats::rnbinom(120, mu = 8, size = 3))

# Two distributions evaluated at the same origins.
evaluate <- function(family) {
  garma_cv(y ~ 1, d, family = family, ar_lags = 1, initial = 100, h = 3, step = 5,
           nsim = 500, seed = 1)$overall
}
rbind(Poisson = evaluate(gamlss.dist::PO), NBI = evaluate(gamlss.dist::NBI))
}
\keyword{models}
\keyword{ts}
