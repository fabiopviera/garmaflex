\name{KUM_Q}
\alias{KUM_Q}
\title{Família Kumaraswamy parametrizada por quantil (KARMA)}
\usage{
KUM_Q(mu_link = "logit", tau = 0.5)
}
\arguments{
  \item{mu_link}{Função de ligação para o quantil condicional \code{mu} em
  \eqn{(0, 1)} (padrão \code{"logit"}).}
  \item{tau}{Ordem do quantil em \eqn{(0, 1)} parametrizado por \code{mu}.
  O padrão \code{tau = 0.5} parametriza diretamente a mediana condicional.}
}
\description{
Constrói a distribuição Kumaraswamy em \eqn{(0, 1)} parametrizada pelo
\eqn{\tau}-ésimo quantil condicional \code{mu} e parâmetro de precisão/forma
positivo \code{phi}, conforme Bayer, Bayer e Pumi (2017) para modelos KARMA.
}
\details{
Com \eqn{\phi > 0} e \eqn{\mu \in (0, 1)}, o segundo parâmetro de forma da
Kumaraswamy é determinado por \eqn{\psi = \log(1 - \tau) / \log(1 - \mu^\phi)},
garantindo que \eqn{P(Y \le \mu \mid \mathcal{F}_{t-1}) = \tau}.
O gerador usa \code{r(n, mu, phi)}. O cálculo de \eqn{\log(\psi)}
evita perder precisão quando \eqn{\mu^\phi} se aproxima de zero ou um. A família
fornece densidade estável em escala log, acumulada, função quantílica
(compatível com \code{\link{garma_centiles}()}) e gerador aleatório.
}
\value{Objeto de família contínua unitária aceito por \code{\link{garma_fit}()}.}
\examples{
set.seed(42)
fam <- KUM_Q(tau = 0.5)
d <- data.frame(y = fam$garma_distribution$r(120, mu = 0.65, phi = 4))
fit <- garma_fit(y ~ 1, d, family = fam, ar_lags = 1, trace = FALSE)
summary(fit)
}
