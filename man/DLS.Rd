\name{DLS}
\alias{DLS}
\title{Discrete Log-Symmetric Families}
\usage{
DLS(kernel = c("normal", "t", "contaminated", "power", "bs", "bst"),
    df = 4, omega = 0.5, delta = 0.5, xi = -0.5, gamma = 0.5, estimate = NULL)
}
\arguments{
  \item{kernel}{Symmetric distribution of \eqn{Z}. See the details.}
  \item{df}{Degrees of freedom of \code{"t"} and \code{"bst"}, positive.}
  \item{omega, delta}{Weight and relative precision of the contaminating component of
  \code{"contaminated"}, both in \eqn{(0, 1)}.}
  \item{xi}{Shape of \code{"power"}, in \eqn{(-1, 1]}.}
  \item{gamma}{Shape of \code{"bs"} and \code{"bst"}, positive.}
  \item{estimate}{Names of the shape parameters to estimate; the values above are then
  their initial values. The default estimates all those of the kernel except \code{df}.
  Use \code{character(0)} to keep all of them fixed.}
}
\description{
Creates a family for counts obtained by rounding down a positive log-symmetric variable.
}
\details{
Let \eqn{X = \mu \exp(\sigma Z)}, where \eqn{Z} is symmetric around zero, and
\eqn{Y = \lfloor X \rfloor}. Then
\deqn{
P(Y = y) = F_Z\left\{\frac{\log (y + 1) - \log \mu}{\sigma}\right\}
- F_Z\left\{\frac{\log y - \log \mu}{\sigma}\right\}, \quad y = 0, 1, \ldots,
}
where the second term is zero for \eqn{y = 0}. Both \code{mu} and \code{sigma} are
positive, with log links. \code{mu} is the median of \eqn{X}, and the median of the
count is \eqn{\lceil \mu \rceil - 1}.

The kernels are:
\describe{
  \item{\code{"normal"}}{\eqn{Z} is standard normal.}
  \item{\code{"t"}}{\eqn{Z} has a Student t distribution with \code{df} degrees of
  freedom.}
  \item{\code{"contaminated"}}{\eqn{Z} is standard normal with probability
  \eqn{1 - \omega} and normal with variance \eqn{1 / \delta} with probability
  \eqn{\omega}.}
  \item{\code{"power"}}{the density of \eqn{Z} is proportional to
  \eqn{\exp(-|z|^r / 2)}, with \eqn{r = 2 / (1 + \xi)}. It is normal for
  \eqn{\xi = 0}, with lighter tails for negative and heavier tails for positive
  \eqn{\xi}.}
  \item{\code{"bs"}}{\eqn{(2 / \gamma) \sinh(Z / 2)} is standard normal, the
  Birnbaum-Saunders kernel.}
  \item{\code{"bst"}}{the same quantity has a Student t distribution with \code{df}
  degrees of freedom.}
}

The estimated shape parameters appear in \code{coef()} on their link scales: logit for
\code{omega} and \code{delta}, log for \code{df} and \code{gamma}, and logit of
\eqn{(\xi + 1) / 2} for \code{xi}.

The relative dispersion depends on \code{sigma}, not on \code{mu}. In series whose level
changes a lot, a constant \code{sigma} may be too restrictive; consider
\code{param_formula = list(sigma = ~ x)} in \code{\link{garma_fit}()}.

The mean of \eqn{Y} is not finite with \code{"t"}, with \code{"bst"} if
\eqn{\sigma \ge \nu / 2}, where \eqn{\nu} is \code{df}, and with \code{"power"} if
\eqn{\xi = 1} and \eqn{\sigma \ge 1/2}. Point forecasts use the median by default.
}
\value{Family object of type \code{"Discrete"}, for the argument \code{family} of
\code{\link{garma_fit}()}.}
\seealso{\code{\link{garma_fit}()}, \code{\link{garma_family}()}.}
\examples{
set.seed(1)
d <- data.frame(y = floor(stats::rlnorm(100, log(30), 0.35)))
fit <- garma_fit(y ~ 1, d, family = DLS("normal"), ar_lags = 1, trace = FALSE)
summary(fit)
head(fitted(fit, type = "median"))
predict(fit, h = 2, nsim = 100, seed = 1)
}
\keyword{distribution}
\keyword{models}
