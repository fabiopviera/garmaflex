\name{garma_fit}
\alias{garma_fit}
\title{Fit a GARMA Model with Selected Lags}
\usage{
garma_fit(formula, data, family = gamlss.dist::NO, ar_lags = integer(),
          ma_lags = integer(), condition = NULL, zero = 0.1,
          lag_transform = NULL, distribution = list(),
          ma_init = c("regression", "zero_error", "baseline", "backcast", "garmafit"),
          ma_scale = c("predictor", "response"), start = NULL,
          optimizer = c("nlminb", "optim"), control = list(),
          hessian = TRUE, trace = TRUE,
          vcov_method = c("auto", "hessian", "opg", "sandwich"),
          score_tol = 0.01, trace_every = 25L,
          method = c("BFGS", "Nelder-Mead", "CG"), sp = 1, knots = NULL,
          ar_type = c("centered", "direct"), n_starts = 1L,
          param_formula = NULL)
}
\arguments{
  \item{formula}{Regression formula for the predictor of \code{mu}. It accepts
  the usual \code{model.matrix()} terms, \code{offset()} and univariate splines
  such as \code{s(x, k = 8, bs = "tp")}. The response cannot be a regressor; use
  \code{ar_lags} for its past values.}
  \item{data}{Data frame in time order, at regular intervals, with a univariate
  numeric response and no missing values.}
  \item{family}{Conditional distribution: the name of a \pkg{gamlss.dist} family,
  its constructor, a \code{gamlss.family} object, a compatible
  \code{gamlss2.family} object (see \code{\link{as_garma_family}()}), or a family
  from \code{\link{DLS}()}, \code{\link{KUM_Q}()}, \code{\link{UW_Q}()},
  \code{\link{UO_A}()}, \code{\link{UO_B}()} or \code{\link{garma_family}()}.}
  \item{ar_lags, ma_lags}{Vectors of positive integer lags, not necessarily
  consecutive. An empty vector omits the component; lags that are not listed have
  coefficient zero.}
  \item{condition}{Number of initial observations on which the likelihood is
  conditioned. The default is the largest lag, or zero in a static model.}
  \item{zero}{Constant in \eqn{(0, 1)} that replaces zeros, only in the lagged
  terms, when a discrete or mixed family has a log link. For mixed families on
  \eqn{[0, 1]}, it also moves zeros and ones to the interior.}
  \item{lag_transform}{Vectorized function \eqn{h} applied to the response in the
  lagged terms. The default is the link of \code{mu}, with \code{zero} when needed.
  The choice is up to the user when \code{mu} is not on the scale of the response.
  In \code{LOGNO}, for instance, the link is the identity but \code{mu} is the mean
  of \eqn{\log Y}; with AR or MA terms, use \code{lag_transform = log}.}
  \item{distribution}{Optional list with functions \code{d}, \code{p}, \code{r},
  \code{q}, \code{p_left} and \code{score} that replace or complement those of the
  family. See \code{\link{garma_family}()} for their signatures.}
  \item{ma_init}{Values of \eqn{\eta_t} and \eqn{\mu_t} in the conditioning period.
  \code{"regression"} (default) uses \eqn{\eta_t = b_t}; \code{"baseline"} and
  \code{"backcast"} are other names for the same rule. \code{"zero_error"} sets the
  initial innovations to zero. \code{"garmafit"} sets \eqn{\eta_t = 0}, as
  \code{garmaFit()} in package \code{gamlss.util} does. It has no effect without
  MA terms.}
  \item{ma_scale}{Scale of the MA innovation. \code{"predictor"} (default) uses
  \eqn{e_t = z_t - \eta_t}; \code{"response"} uses \eqn{e_t = y_t - \mu_t}.}
  \item{start}{Optional initial values in the order of \code{coef()}: regression,
  AR, MA and the other parameters on their link scales. If named, use the names of
  \code{coef()}.}
  \item{optimizer}{Optimization function: \code{"nlminb"} (default) or
  \code{"optim"}. The old form \code{"Nelder-Mead"} is still accepted, with a
  warning.}
  \item{control}{List of controls for the optimizer, or an object from
  \code{\link{garma_control}()}. Arguments given directly to \code{garma_fit()} take
  precedence over that object.}
  \item{hessian}{If \code{TRUE}, computes the covariance matrices and their
  numerical checks. With \code{FALSE}, only the estimates are computed.}
  \item{trace}{\code{TRUE} (or \code{"compact"}) shows the iterations and the
  log-likelihood; \code{"full"} uses the native trace of the optimizer;
  \code{FALSE} (or \code{"none"}) shows nothing.}
  \item{vcov_method}{Covariance matrix returned by \code{vcov()}. See the section
  on inference.}
  \item{score_tol}{Largest acceptable normalized score at the solution. Above it,
  no covariance matrix is computed.}
  \item{trace_every}{Number of iterations between lines of the compact trace.}
  \item{method}{Algorithm for \code{optim}: BFGS (default), Nelder-Mead or CG.
  Ignored with \code{optimizer = "nlminb"}.}
  \item{sp}{Fixed nonnegative smoothing parameter, a single value or one per
  penalty matrix. \code{sp = 0} gives an unpenalized basis. It is not estimated.}
  \item{knots}{Optional list of knots passed to \code{mgcv::smoothCon()}.}
  \item{ar_type}{AR specification. \code{"centered"} (default) uses the deviation of
  the lagged response from its regression predictor; \code{"direct"} uses the lagged
  response itself.}
  \item{n_starts}{Number of starting points, from 1 to 5. The first is the default
  one, or \code{start}; the others change the AR and MA coefficients. The highest
  maximum among the converged fits with admissible roots is kept. It is useful when
  AR and MA coefficients have opposite signs, a case with local maxima. It has no
  effect without AR or MA terms.}
  \item{param_formula}{Named list of one-sided formulas with regressors for the
  other parameters of the distribution, such as
  \code{list(sigma = ~ x1, nu = ~ x2)}. Parameters not in the list are constant.
  Only linear terms are accepted, without \code{s()} or \code{offset()}, and the
  response cannot be a regressor.}
}
\description{
Fits a GARMA model by conditional maximum likelihood. The parameter \code{mu} of
the conditional distribution has regressors, spline terms and AR and MA terms; the
other parameters are constant or have linear regressors.
}
\details{
\subsection{Model}{
Given the past, \eqn{Y_t} follows the chosen distribution with
\eqn{g(\mu_t) = \eta_t}. Let \eqn{b_t} be the regression part of the predictor,
including offset and splines, and \eqn{z_t = h(y_t)} the transformed response,
where \eqn{h} is \code{lag_transform}. Then
\deqn{
\eta_t = b_t + \sum_{i \in \mathcal{A}} \phi_i (z_{t-i} - \kappa b_{t-i})
+ \sum_{j \in \mathcal{M}} \theta_j e_{t-j},
}
where \eqn{\mathcal{A}} and \eqn{\mathcal{M}} are the lags in \code{ar_lags} and
\code{ma_lags}, \eqn{\kappa = 1} for \code{ar_type = "centered"} and
\eqn{\kappa = 0} for \code{ar_type = "direct"}. The innovation \eqn{e_t} depends on
\code{ma_scale}.

Without AR terms the two specifications are identical. With only an intercept they
differ in its value, \eqn{b_{direct} = b_{centered} (1 - \sum_i \phi_i)}, and in the
initial states. With covariates that change over time they are different models: in
the direct form, the effect of a covariate carries over to later times through the
AR terms.

\code{mu} is not always the mean. In some families it is the median, another
quantile or a location parameter; see the documentation of the family.
}

\subsection{Other parameters}{
With \code{param_formula}, a parameter \eqn{\vartheta} of the distribution follows
\eqn{g_\vartheta(\vartheta_t) = w_t^\top \gamma}, without AR or MA terms. In
\code{coef()}, its coefficients have names such as \code{sigma:(Intercept)} and
\code{sigma:x1}; a constant parameter appears as \code{link:sigma}. All of them are
on the link scale. The functions of the family must be vectorized in the modelled
parameter.
}

\subsection{Estimation}{
The likelihood is conditional on the first \code{condition} observations. To compare
models by AIC or BIC, use the same \code{condition} in all of them;
\code{\link{garma_select}()} does this.

After the fit, check \code{convergence}, which should be 0, and \code{max_score},
which should be close to zero. Roots of the AR and MA polynomials inside the unit
circle give a warning. For non-Gaussian models, roots outside the circle do not
prove stationarity or invertibility.

Another warning appears when the AR and MA terms almost cancel, that is, when a
combination of the AR terms has nearly the same effect as a combination of the MA
terms (\code{overlap} above 0.99). The coefficients are then poorly identified, and
a model with one AR and one MA term less may be enough.
}

\subsection{Inference}{
Three covariance matrices are available, all from the score contributions and the
observed information at the solution:
\describe{
  \item{\code{"hessian"}}{the inverse of the observed information, the usual choice
  when the model is correct.}
  \item{\code{"opg"}}{the inverse of the outer product of the scores. Not available
  with splines.}
  \item{\code{"sandwich"}}{\eqn{H^{-1} J H^{-1}}, where \eqn{J} is the outer product
  of the scores. It is less sensitive to a wrong distribution, but assumes
  uncorrelated scores.}
}
\code{"auto"} (default) uses the Hessian. It uses the outer product only when the
Hessian cannot be evaluated, never to hide a singular one. The Hessian is computed
with two step sizes and must be positive definite, well conditioned and agree within
5\% between them. If a matrix fails these checks, the standard errors are \code{NA}
and a warning gives the reason. Use \code{vcov(fit, method = )} to compare the
matrices of one fit.
}

\subsection{Splines}{
The terms \code{s()} use bases from \code{mgcv::smoothCon()}, centered, and the fit
maximizes the conditional log-likelihood minus a quadratic penalty with fixed
\code{sp}. Only univariate terms of numeric covariates in the predictor of \code{mu}
are supported, without \code{by}, shared \code{id} or tensor products. The
covariance and the effective degrees of freedom are conditional on \code{sp}. AIC
and BIC use the effective degrees of freedom and are \code{NA} when the curvature is
not confirmed.
}
}
\value{An object of class \code{garmaflex}. Methods are described in
\link{garmaflex-methods}. The most useful components are:
\item{coefficients}{estimates, also given by \code{coef()}. \code{beta}, \code{ar}
and \code{ma} hold each block.}
\item{convergence, message, iterations}{code of the optimizer (0 means success), its
message and the number of iterations.}
\item{max_score}{largest normalized score at the solution.}
\item{starts}{with \code{n_starts > 1}, a table with the log-likelihood, final score,
convergence and root admissibility (\code{stable}) from each starting point, and
which one was \code{selected}. With splines it also has the penalized
log-likelihood, used in the choice.}
\item{roots}{roots of the AR and MA polynomials.}
\item{overlap}{largest correlation between the effects of the AR and MA terms.}
\item{inference}{covariance matrices, in \code{matrices}, and their numerical checks.}
\item{log_likelihood, penalized_log_likelihood}{conditional log-likelihood, and the
same minus the spline penalty.}
\item{nobs, condition, keep}{number of observations in the likelihood, number of
conditioning observations, and their indices.}
\item{state}{filtered values: regression predictor \code{b}, \code{eta}, \code{mu}
and the other parameters in \code{extra}.}
\item{gradient_use}{gradient evaluations and how many used numerical differences of
the objective.}
\item{family, response, z}{resolved family, response and transformed response.}
}
\seealso{
\link{garmaflex-methods}, \code{\link{garma_select}()},
\code{\link{garma_diagnostics}()}, \code{\link{predict.garmaflex}()},
\code{\link{garma_control}()}, \code{\link{garma_family}()}.
}
\examples{
set.seed(110)
d <- data.frame(y = stats::rpois(160, 5), time = seq_len(160) / 160)
fit <- garma_fit(y ~ time, d, family = gamlss.dist::PO, ar_lags = 1, trace = FALSE)
summary(fit)

# Direct AR specification, with the same conditioning period.
direct <- garma_fit(y ~ time, d, family = "PO", ar_lags = 1, ar_type = "direct",
                    trace = FALSE)
AIC(fit, direct)

# AR and MA terms with opposite signs: try several starting points.
d$z <- 10 + as.numeric(stats::arima.sim(list(ar = 0.8, ma = -0.4), 160))
arma <- garma_fit(z ~ 1, d, ar_lags = 1, ma_lags = 1, n_starts = 3, trace = FALSE)
arma$starts

# A regressor in the scale parameter.
d$x <- stats::rnorm(160)
d$w <- stats::rnorm(160, mean = 3, sd = exp(-0.5 + 0.4 * d$x))
scale_fit <- garma_fit(w ~ 1, d, ar_lags = 1, param_formula = list(sigma = ~ x),
                       trace = FALSE)
coef(scale_fit)
predict(scale_fit, data.frame(x = c(-1, 1)), nsim = 200, seed = 1)
}
\keyword{models}
\keyword{ts}
