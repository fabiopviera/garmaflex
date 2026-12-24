\name{garmaflex-package}
\alias{garmaflex-package}
\alias{garmaflex}
\docType{package}
\title{Generalized ARMA Models with Flexible Conditional Distributions}
\description{
Fits, checks and forecasts generalized autoregressive moving average (GARMA)
models. The parameter \code{mu} of the conditional distribution follows a
regression with autoregressive and moving average terms; the distribution can be
any suitable family from \pkg{gamlss.dist}, one of the families in this package,
or one defined by the user.
}
\details{
A typical analysis has four steps.

\strong{Fit.} \code{\link{garma_fit}()} estimates the model by conditional
maximum likelihood. \code{\link{garma_select}()} compares AR and MA lags, and
\code{\link{garma_control}()} groups the technical options.

\strong{Inspect.} See \link{garmaflex-methods} for \code{summary()},
\code{residuals()}, \code{fitted()} and other methods, and
\code{\link[=confint.garmaflex]{confint}()} for Wald and profile likelihood intervals.
\code{\link{smooth_effects}()} describes spline terms.

\strong{Check.} \code{\link{garma_diagnostics}()} and
\code{\link{plot_diagnostics}()} examine quantile or Cox-Snell residuals,
\code{\link{garma_envelope}()} adds simulated envelopes, and
\code{\link{garma_centiles}()} checks conditional centiles.

\strong{Forecast.} \code{\link[=predict.garmaflex]{predict}()} and
\code{\link{plot_forecast}()} produce predictive distributions,
\code{\link{garma_accuracy}()} and \code{\link{garma_cv}()} evaluate them, and
\code{\link{garma_update}()} adds new observations without refitting.

\strong{Distributions.} Besides \pkg{gamlss.dist}, the package provides discrete
log-symmetric families (\code{\link{DLS}()}) and families on the unit interval
(\code{\link{KUM_Q}()}, \code{\link{UW_Q}()}, \code{\link{UO_A}()} and
\code{\link{UO_B}()}). Use \code{\link{garma_family}()} to define a new one and
\code{\link{as_garma_family}()} to adapt a \code{gamlss2} family.
}
\author{Fábio Prataviera}
\keyword{package}
