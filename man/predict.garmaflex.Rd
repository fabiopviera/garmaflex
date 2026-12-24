\name{predict.garmaflex}
\alias{predict.garmaflex}
\alias{simulate.garmaflex}
\title{Forecast and Simulate Future Values}
\usage{
\method{predict}{garmaflex}(object, newdata = NULL, h = NULL, nsim = 2000L,
        level = 0.95, seed = NULL, ...,
        point = c("auto", "mean", "median"),
        method = c("simulation", "plugin"),
        uncertainty = c("none", "parameters", "bootstrap"),
        innovation = c("model", "residual"), nboot = 200L)

\method{simulate}{garmaflex}(object, nsim = 1L, seed = NULL, newdata = NULL,
         h = NULL, ..., uncertainty = c("none", "parameters", "bootstrap"),
         innovation = c("model", "residual"), nboot = 200L)
}
\arguments{
  \item{object}{Fit returned by \code{\link{garma_fit}()}.}
  \item{newdata}{Data frame with the future values of all covariates, in time order,
  one row per step. It must include those of \code{param_formula}, except with
  \code{method = "plugin"}, and those in \code{offset()}. A missing covariate is an
  error.}
  \item{h}{Number of steps, for models without covariates. The default is 1. With
  \code{newdata}, it must be equal to the number of rows.}
  \item{nsim}{Number of simulated trajectories.}
  \item{level}{Level of the prediction interval.}
  \item{seed}{Optional seed. The state of the generator is restored.}
  \item{...}{Not used.}
  \item{point}{Point forecast from the trajectories. \code{"auto"} (default) uses the
  median if the family defines one or if the mean is not finite, and the mean otherwise.}
  \item{method}{\code{"simulation"} (default) or \code{"plugin"}.}
  \item{uncertainty}{Uncertainty of the parameters. \code{"none"} (default) keeps the
  estimates; \code{"parameters"} draws them from a normal distribution with the covariance
  matrix of the fit; \code{"bootstrap"} refits the model to simulated series and corrects
  the bias of the estimates.}
  \item{innovation}{\code{"model"} (default) draws from the fitted distribution;
  \code{"residual"} resamples the PIT residuals and applies the quantile function.}
  \item{nboot}{Number of refits with \code{uncertainty = "bootstrap"}.}
}
\description{
Forecasts the steps after the end of the series, by simulation or with a single
deterministic path.
}
\details{
\subsection{Simulation}{
Each trajectory draws one value per step and feeds it back into the recursion. The point
forecast and the limits are the mean or median and the quantiles of the trajectories at
each step. Quantiles are of type 1 in discrete and mixed families and of type 7 in the
others.
}

\subsection{Plug-in}{
\code{method = "plugin"} replaces the future response by \eqn{\mu_t} and the transformed
response by \code{lag_transform} of \eqn{\mu_t}, so that future innovations are zero. It
gives no interval. Beyond the first step it can differ from the mean and from the median
of the predictive distribution.
}

\subsection{Uncertainty}{
With \code{uncertainty = "none"}, the intervals ignore the estimation error and tend to
be narrow in short series. In the other options each trajectory uses one set of
parameters, and the state is recomputed from the observed series. Invalid sets are
drawn again, and so are those with inadmissible roots if the fit has admissible ones.

\code{"parameters"} needs a fit with a valid covariance matrix. \code{"bootstrap"} does
not, but fits the model \code{nboot} times. In short series, estimates tend to
understate the dependence and the dispersion, and the refits repeat this bias; each of
them is therefore shifted by minus twice the average bias. The shift is reduced if the
resulting model is invalid. Smoothing parameters remain fixed.

\code{innovation = "residual"} depends less on the chosen distribution, but can only
produce the shocks observed in the sample. The family must be discrete or have a
quantile function. It can be combined with any value of \code{uncertainty}.

In a simulation study with a gamma AR(1) model and series of 40, 80 and 200 observations,
\code{uncertainty = "bootstrap"} with \code{innovation = "residual"} had, on average, the
coverage closest to the nominal one. The study covered a single model.
}

\subsection{Finite mean}{
Some distributions have no finite mean for certain parameters. This is checked in
\code{\link{DLS}()}, in the families \code{TF}, \code{GT}, \code{PARETO2},
\code{PARETO2o}, \code{IGAMMA} and \code{GB2} of \pkg{gamlss.dist}, and in those created
with \code{mean_finite}. In the others, the check is up to the user.
}
}
\value{
\code{simulate()} returns a matrix with one row per step and one column per trajectory.
\code{predict()} returns a data frame with one row per step: with simulation, the columns
\code{h}, \code{mean} or \code{median}, \code{lower} and \code{upper}; with the plug-in,
\code{h}, \code{mu} and \code{eta}.
}
\seealso{\code{\link{plot_forecast}()}, \code{\link{garma_accuracy}()},
\code{\link{garma_cv}()}, \code{\link{garma_update}()}.}
\examples{
set.seed(40)
d <- data.frame(y = rKUM_Q(180, mu = 0.5, phi = 2))
fit <- garma_fit(y ~ 1, d, family = KUM_Q(), ar_lags = 1:2, trace = FALSE)
predict(fit, h = 5, nsim = 200, seed = 1)
predict(fit, h = 5, method = "plugin")

# Uncertainty of the parameters and resampled residuals.
predict(fit, h = 3, nsim = 200, seed = 1, uncertainty = "parameters")
predict(fit, h = 3, nsim = 200, seed = 1, innovation = "residual")
}
\keyword{models}
\keyword{ts}
