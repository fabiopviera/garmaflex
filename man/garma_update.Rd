\name{garma_update}
\alias{garma_update}
\title{Incorporar novas observações sem reestimar}
\usage{
garma_update(object, newdata)
}
\arguments{
  \item{object}{Ajuste retornado por \code{\link{garma_fit}()}.}
  \item{newdata}{Observações imediatamente posteriores à série do ajuste, com a
  resposta e as covariáveis.}
}
\value{Objeto \code{garmaflex} com a série ampliada e o estado recalculado.}
\description{
Acrescenta observações à série e recalcula o estado do modelo, mantendo os
parâmetros. A previsão seguinte parte da nova origem.
}
\details{
Coeficientes, covariância, log-verossimilhança e número de observações
continuam sendo os do ajuste original; por isso, \code{AIC()} e
\code{summary()} não descrevem a série ampliada, e \code{summary()} informa
quantas observações foram acrescentadas. Resíduos e valores ajustados
incluem as novas observações.
}
\seealso{\code{\link{garma_cv}()} com \code{refit = FALSE}.}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
novo <- garma_update(fit, d[111:120, , drop = FALSE])
predict(novo, h = 2, nsim = 500, seed = 1)
}
