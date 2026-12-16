\name{UO}
\alias{UO}
\alias{UO_A}
\alias{UO_B}
\alias{UW_Q}
\title{Famílias Unit-Omega (reparametrizações A e B) e Unit-Weibull quantílica}
\usage{
UO(param = c("A", "B"), mu_link = "logit")

UO_A(mu_link = "logit")

UO_B(mu_link = "logit")

UW_Q(mu_link = "logit", tau = 0.5)
}
\arguments{
  \item{param}{Reparametrização da Unit-Omega na mediana: \code{"A"}
  (parâmetros \code{mu} e \code{beta}) ou \code{"B"} (parâmetros \code{mu} e
  \code{lambda}).}
  \item{mu_link}{Função de ligação para a mediana/quantil condicional
  \code{mu} em \eqn{(0, 1)} (padrão \code{"logit"}).}
  \item{tau}{Ordem do quantil em \eqn{(0, 1)} parametrizado por \code{mu} na
  Unit-Weibull \code{UW_Q()} (padrão \code{tau = 0.5}, mediana).}
}
\description{
Constrói famílias contínuas no suporte aberto \eqn{(0, 1)} para
\code{\link{garma_fit}()} implementadas apenas em R base com aritmética
numericamente estável em caudas extremas.
}
\details{
A família \strong{Unit-Omega} possui função de sobrevivência
\eqn{S(y \mid \alpha, \beta) = \exp(-\alpha H(y, \beta))}, com
\eqn{H(y, \beta) = \log((1 + y^\beta) / (1 - y^\beta))}:
\itemize{
  \item \code{UO_A()} (ou \code{UO("A")}) parametriza pela mediana condicional
  \eqn{\mu \in (0, 1)} e forma \eqn{\beta > 0}, com
  \eqn{\alpha(\mu, \beta) = \log(2) / H(\mu, \beta)}.
  \item \code{UO_B()} (ou \code{UO("B")}) parametriza pela mediana condicional
  \eqn{\mu \in (0, 1)} e coordenada \eqn{\lambda > 0}, de modo que
  \eqn{\beta(\mu, \lambda) = \lambda / (-\log \mu)} e
  \eqn{\alpha(\lambda) = \log(2) / H(e^{-\lambda}, 1)} independe de \eqn{\mu}.
}
\code{UW_Q()} implementa a distribuição \strong{Unit-Weibull} parametrizada
pelo \eqn{\tau}-ésimo quantil condicional \code{mu} e forma \code{s > 0}.
Todas fornecem \code{d}, \code{p}, \code{q} e \code{r}, integrando-se
diretamente a \code{\link{garma_fit}()}, \code{\link{garma_diagnostics}()},
\code{\link{garma_centiles}()}, \code{\link{garma_envelope}()} e
\code{residuals(..., type = "cox-snell")}.
}
\value{Objeto de família contínua unitária aceito por \code{\link{garma_fit}()}.}
\examples{
set.seed(123)
famA <- UO_A()
d <- data.frame(y = famA$garma_distribution$r(150, mu = 0.6, beta = 2.5))
fitA <- garma_fit(y ~ 1, d, family = famA, ar_lags = 1, trace = FALSE)
fitB <- garma_fit(y ~ 1, d, family = UO_B(), ar_lags = 1, trace = FALSE)
fitW <- garma_fit(y ~ 1, d, family = UW_Q(), ar_lags = 1, trace = FALSE)
c(AIC_A = AIC(fitA), AIC_B = AIC(fitB), AIC_UW = AIC(fitW))
}
