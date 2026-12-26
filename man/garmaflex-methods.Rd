\name{garmaflex-methods}
\alias{garmaflex-methods}
\alias{summary.garmaflex}
\alias{print.summary.garmaflex}
\alias{print.garmaflex}
\alias{coef.garmaflex}
\alias{vcov.garmaflex}
\alias{logLik.garmaflex}
\alias{nobs.garmaflex}
\alias{fitted.garmaflex}
\alias{residuals.garmaflex}
\alias{formula.garmaflex}
\alias{model.matrix.garmaflex}
\title{Methods for Fitted GARMA Models}
\usage{
\method{summary}{garmaflex}(object, ...)

\method{print}{summary.garmaflex}(x, digits = max(3L, getOption("digits") - 3L), ...)

\method{print}{garmaflex}(x, ...)

\method{coef}{garmaflex}(object, ...)

\method{vcov}{garmaflex}(object, ..., method = c("selected", "hessian", "opg", "sandwich"))

\method{logLik}{garmaflex}(object, ...)

\method{nobs}{garmaflex}(object, ...)

\method{fitted}{garmaflex}(object, type = c("mu", "link", "median"), ...)

\method{residuals}{garmaflex}(object,
          type = c("quantile", "cox-snell", "response", "link", "pit"),
          seed = NULL, ...)

\method{formula}{garmaflex}(x, ...)

\method{model.matrix}{garmaflex}(object, ...)
}
\arguments{
  \item{object, x}{Fit returned by \code{\link{garma_fit}()}, or its summary in
  \code{print()}.}
  \item{digits}{Number of significant digits.}
  \item{method}{Covariance matrix. \code{"selected"} (default) returns the one chosen
  by \code{vcov_method} in the fit; the others are described in
  \code{\link{garma_fit}()}. An unavailable matrix is filled with \code{NA}, with a
  warning.}
  \item{type}{In \code{fitted()} and \code{residuals()}, the quantity to return. See
  the details.}
  \item{seed}{Optional seed for the randomized residuals of discrete and mixed
  families. The state of the generator is restored.}
  \item{...}{Not used.}
}
\description{
Extract and summarize the results of \code{\link{garma_fit}()}.
}
\details{
\subsection{Coefficients and covariance}{
\code{coef()} and \code{vcov()} are on the estimation scale. The names are
\code{beta:x} for regression, \code{ar1} and \code{ma1} for lags, \code{link:sigma}
for a constant parameter and \code{sigma:x} for one with regressors. With a log link,
\code{exp()} brings a constant parameter to its own scale; \code{summary()} also shows
it there.
}

\subsection{Summary}{
\code{summary()} shows Wald tests, information criteria, the smallest modulus of the
AR and MA roots, the final score and the checks of the covariance matrix. The tests
of the other parameters refer to the link scale: with a log link, the null value is
1, not 0. Coefficients of a spline basis have no individual test. For
\code{\link{UO_B}()} with constant \code{alpha}, the component
\code{extra_inference} has the estimate of \code{alpha}, its standard error by the
delta method and a 95\% interval computed on the log scale.
}

\subsection{Fitted values}{
\describe{
  \item{\code{"mu"}}{the parameter \code{mu}, which is not always the mean.}
  \item{\code{"link"}}{the predictor \eqn{\eta_t}.}
  \item{\code{"median"}}{the conditional median. The family needs a median or a
  quantile function.}
}
The name of another parameter, such as \code{type = "sigma"}, returns its values.
}

\subsection{Residuals}{
Let \eqn{u_t} be the conditional distribution function at \eqn{y_t}. Where the
distribution has a point mass, \eqn{u_t} is drawn uniformly between
\eqn{P(Y_t < y_t)} and \eqn{P(Y_t \le y_t)}.
\describe{
  \item{\code{"quantile"}}{\eqn{\Phi^{-1}(u_t)}, approximately standard normal when
  the model is correct (Dunn and Smyth, 1996).}
  \item{\code{"cox-snell"}}{\eqn{-\log(1 - u_t)}, approximately exponential with
  mean 1 when the model is correct (Cox and Snell, 1968).}
  \item{\code{"pit"}}{\eqn{u_t} itself, approximately uniform.}
  \item{\code{"response"}}{\eqn{y_t - \mu_t}.}
  \item{\code{"link"}}{\eqn{z_t - \eta_t}, the innovation used with
  \code{ma_scale = "predictor"}.}
}
The first three should also show no serial dependence.
}

The first \code{condition} values of \code{fitted()} and \code{residuals()} are
\code{NA}, so that both keep the length of the series.
}
\value{
\code{summary()} returns an object of class \code{summary.garmaflex}, a list with
the table of coefficients, \code{aic}, \code{bic}, \code{aicc}, \code{roots} and the
other quantities printed. \code{coef()}, \code{fitted()} and \code{residuals()}
return numeric vectors; \code{vcov()} and \code{model.matrix()}, matrices;
\code{nobs()}, the number of observations in the likelihood; and \code{formula()},
the formula of \code{mu}. \code{logLik()} returns an object of class \code{logLik},
so that \code{AIC()} and \code{BIC()} work. The \code{print()} methods return their
argument invisibly.
}
\references{
Cox, D. R. and Snell, E. J. (1968).
A general definition of residuals.
\emph{Journal of the Royal Statistical Society, Series B}, \bold{30}(2), 248--265.
\href{https://doi.org/10.1111/j.2517-6161.1968.tb00724.x}{DOI}.

Dunn, P. K. and Smyth, G. K. (1996).
Randomized quantile residuals.
\emph{Journal of Computational and Graphical Statistics}, \bold{5}(3), 236--244.
\href{https://doi.org/10.1080/10618600.1996.10474708}{DOI}.
}
\seealso{
\code{\link{garma_fit}()}, \code{\link{confint.garmaflex}()},
\code{\link{predict.garmaflex}()}, \code{\link{garma_diagnostics}()}.
}
\examples{
set.seed(1)
d <- data.frame(x = stats::rnorm(120))
d$y <- stats::rpois(120, exp(1 + 0.3 * d$x))
fit <- garma_fit(y ~ x, d, family = gamlss.dist::PO, ar_lags = 1, trace = FALSE)
summary(fit)
c(AIC = AIC(fit), BIC = BIC(fit), n = nobs(fit))

# Standard errors from two covariance matrices.
cbind(hessian = sqrt(diag(vcov(fit))),
      sandwich = sqrt(diag(vcov(fit, method = "sandwich"))))

head(fitted(fit))
head(residuals(fit, seed = 1))
}
\keyword{models}
\keyword{ts}
