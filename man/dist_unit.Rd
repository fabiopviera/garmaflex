\name{dist_unit}
\alias{dist_unit}
\alias{KUM_Q}
\alias{UW_Q}
\alias{UO}
\alias{UO_A}
\alias{UO_B}
\alias{dKUM_Q}
\alias{pKUM_Q}
\alias{qKUM_Q}
\alias{rKUM_Q}
\alias{dUW_Q}
\alias{pUW_Q}
\alias{qUW_Q}
\alias{rUW_Q}
\alias{dUO_A}
\alias{pUO_A}
\alias{qUO_A}
\alias{rUO_A}
\alias{dUO_B}
\alias{pUO_B}
\alias{qUO_B}
\alias{rUO_B}

\title{Distributions on the Unit Interval}
\usage{
KUM_Q(mu_link = "logit", tau = 0.5)

UW_Q(mu_link = "logit", tau = 0.5)

UO(param = c("A", "B"), mu_link = "logit")

UO_A(mu_link = "logit")

UO_B(mu_link = "logit")

dKUM_Q(x, mu = 0.5, phi = 2, tau = 0.5, log = FALSE)

pKUM_Q(q, mu = 0.5, phi = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

qKUM_Q(p, mu = 0.5, phi = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

rKUM_Q(n, mu = 0.5, phi = 2, tau = 0.5)

dUW_Q(x, mu = 0.5, s = 2, tau = 0.5, log = FALSE)

pUW_Q(q, mu = 0.5, s = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

qUW_Q(p, mu = 0.5, s = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

rUW_Q(n, mu = 0.5, s = 2, tau = 0.5)

dUO_A(x, mu = 0.5, beta = 2, log = FALSE)

pUO_A(q, mu = 0.5, beta = 2,
  lower.tail = TRUE, log.p = FALSE)

qUO_A(p, mu = 0.5, beta = 2,
  lower.tail = TRUE, log.p = FALSE)

rUO_A(n, mu = 0.5, beta = 2)

dUO_B(x, mu = 0.5, alpha = 2, log = FALSE)

pUO_B(q, mu = 0.5, alpha = 2,
  lower.tail = TRUE, log.p = FALSE)

qUO_B(p, mu = 0.5, alpha = 2,
  lower.tail = TRUE, log.p = FALSE)

rUO_B(n, mu = 0.5, alpha = 2)
}

\arguments{
  \item{x, q}{Vector of values.}
  \item{p}{Vector of probabilities, or of log-probabilities if \code{log.p = TRUE}.}
  \item{n}{Number of values to generate. If its length is greater than 1, the length is
  used.}
  \item{mu}{Median, in the Unit-Omega families, or quantile of order \code{tau}, in the
  others, between 0 and 1.}
  \item{phi, s, beta, alpha}{Positive shape parameter of the Kumaraswamy, Unit-Weibull,
  Unit-Omega A and Unit-Omega B families, respectively.}
  \item{tau}{Order of the quantile given by \code{mu}, between 0 and 1. The default, 0.5,
  is the median. In \code{KUM_Q()} and \code{UW_Q()} it is a single value, fixed in the
  model.}
  \item{log, log.p}{If \code{TRUE}, densities or probabilities are on the log scale.}
  \item{lower.tail}{If \code{TRUE} (default), probabilities are \eqn{P(Y \le q)};
  otherwise, \eqn{P(Y > q)}.}
  \item{mu_link}{Link of \code{mu}.}
  \item{param}{Parameterization of the Unit-Omega distribution: \code{"A"}, with
  \code{mu} and \code{beta}, or \code{"B"}, with \code{mu} and \code{alpha}.}
}
\description{
Families for \code{\link{garma_fit}()} with responses strictly between 0 and 1, and their
density, distribution, quantile and random generation functions. In all of them \code{mu}
is a quantile of the response, by default the median.
}
\details{
\code{KUM_Q()}, \code{UW_Q()}, \code{UO_A()} and \code{UO_B()} create families for
\code{garma_fit()}; \code{UO("A")} and \code{UO("B")} are the same as the last two. The
other functions follow the conventions of R and can be used on their own.

\subsection{Kumaraswamy}{
The distribution function is
\deqn{F(y) = 1 - (1 - y^\phi)^\psi, \quad 0 < y < 1,}
with \eqn{\phi, \psi > 0}. Setting
\deqn{\psi = \frac{\log(1 - \tau)}{\log(1 - \mu^\phi)}}
makes \eqn{\mu} the quantile of order \eqn{\tau}. The parameters are \code{mu} and
\code{phi}.
}

\subsection{Unit-Weibull}{
The distribution function is
\deqn{F(y) = \exp\{-a (-\log y)^s\}, \quad 0 < y < 1,}
with \eqn{a, s > 0}. Setting
\deqn{a = \frac{-\log \tau}{(-\log \mu)^s}}
makes \eqn{\mu} the quantile of order \eqn{\tau}. The parameters are \code{mu} and
\code{s}.
}

\subsection{Unit-Omega}{
The distribution function is
\deqn{F(y) = 1 - \exp\{-\alpha H(y, \beta)\}, \quad
H(y, \beta) = \log\left(\frac{1 + y^\beta}{1 - y^\beta}\right), \quad 0 < y < 1,}
with \eqn{\alpha, \beta > 0}. Two parameterizations make \eqn{\mu} the median.

In \code{UO_A()}, the parameters are \code{mu} and \code{beta}, and
\deqn{\alpha = \frac{\log 2}{H(\mu, \beta)}.}

In \code{UO_B()}, the parameters are \code{mu} and \code{alpha}, and
\deqn{\beta = \frac{\log[\tanh\{\log(2) / (2 \alpha)\}]}{\log \mu}.}

They describe the same distribution at a single time. In a GARMA model they differ,
because \code{mu} changes over time while the other parameter is constant or follows its
own regressors.
}

\subsection{In a GARMA model}{
The shape parameter has a log link. It is constant, with the coefficient
\code{link:phi}, \code{link:s}, \code{link:beta} or \code{link:alpha} on the log scale,
or has regressors through \code{param_formula}. In both cases a value of 1, not 0, is the
null hypothesis of the test in \code{summary()} for a constant parameter.

The response must be strictly between 0 and 1. For data with zeros or ones, consider the
inflated beta families of \pkg{gamlss.dist}.
}

\subsection{Numerical details}{
Numeric arguments are recycled. Invalid parameters or probabilities give \code{NaN} with a
warning. The density is zero outside the open interval, and the distribution function has
its exact limits there. Both tails are computed directly, also on the log scale. Interior
quantiles that would round to 0 or 1 are moved to the nearest number inside the interval,
so in the extreme tails \code{p} and \code{q} may not be exact inverses of each other.
}
}
\value{
The family functions return an object for the argument \code{family} of
\code{\link{garma_fit}()}. The functions with prefixes \code{d}, \code{p}, \code{q} and
\code{r} return numeric vectors of densities, probabilities, quantiles and random values.
}
\references{

Bayer, F. M., Bayer, D. M. and Pumi, G. (2017).
Kumaraswamy autoregressive moving average models for double bounded
environmental data.
\emph{Journal of Hydrology}, \bold{555}, 385--396.
\href{https://doi.org/10.1016/j.jhydrol.2017.10.006}{DOI}.

Dombi, J., Jónás, T., Tóth, Z. E. and Árva, G. (2019).
The omega probability distribution and its applications in reliability
theory.
\emph{Quality and Reliability Engineering International},
\bold{35}(2), 600--626.
\href{https://doi.org/10.1002/qre.2425}{DOI}.

Mazucheli, J., Menezes, A. F. B., Fernandes, L. B.,
de Oliveira, R. P. and Ghitany, M. E. (2020).
The unit-Weibull distribution as an alternative to the Kumaraswamy
distribution for the modeling of quantiles conditional on covariates.
\emph{Journal of Applied Statistics}, \bold{47}(6), 954--974.
\href{https://doi.org/10.1080/02664763.2019.1657813}{DOI}.

Prataviera, F. and Cordeiro, G. M. (2024).
The Unit Omega Distribution, Properties and Its Application.
\emph{American Journal of Mathematical and Management Sciences},
\bold{43}(2), 109--122.
\href{https://doi.org/10.1080/01966324.2024.2310648}{DOI}.

Pumi, G., Prass, T. S. and Taufemback, C. G. (2024).
Unit-Weibull autoregressive moving average models.
\emph{TEST}, \bold{33}(1), 204--229.
\href{https://doi.org/10.1007/s11749-023-00893-8}{DOI}.

}

\seealso{
\code{\link{garma_fit}()}, \code{\link{garma_family}()}, \code{\link{DLS}()}.
}
\examples{
# mu is the median, or the quantile of order tau.
pUO_A(0.6, mu = 0.6, beta = 2)
qKUM_Q(0.25, mu = 0.6, phi = 2, tau = 0.25)
qUW_Q(0.25, mu = 0.6, s = 2, tau = 0.25)

# Upper tail on the log scale.
pUO_A(0.99, mu = 0.6, beta = 2, lower.tail = FALSE, log.p = TRUE)

# Compare the families on the same series.
set.seed(123)
d <- data.frame(y = rUO_A(150, mu = 0.6, beta = 2.5))
families <- list(KUM = KUM_Q(), UW = UW_Q(), UO_A = UO_A(), UO_B = UO_B())
fits <- lapply(families, function(f) {
  garma_fit(y ~ 1, d, family = f, ar_lags = 1, trace = FALSE)
})
sapply(fits, AIC)
summary(fits$UO_A)
}
\keyword{distribution}
\keyword{models}
\keyword{ts}
