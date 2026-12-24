\name{garma_accuracy}
\alias{garma_accuracy}
\title{Métricas de previsão em um conjunto de teste}
\usage{
garma_accuracy(object, newdata, level = 0.95, nsim = 2000L, seed = NULL,
               point = c("optimal", "median", "mean"),
               uncertainty = c("none", "parameters", "bootstrap"),
               innovation = c("model", "residual"), nboot = 200L)
}
\arguments{
  \item{object}{Ajuste retornado por \code{\link{garma_fit}()}.}
  \item{newdata}{Observações de teste, imediatamente posteriores ao treino,
  com a resposta e as covariáveis.}
  \item{level}{Nível do intervalo preditivo.}
  \item{nsim}{Número de trajetórias simuladas.}
  \item{seed}{Semente opcional.}
  \item{point}{Previsão pontual do MAE e do RMSE. \code{"optimal"} usa a
  mediana no MAE e a média no RMSE; \code{"median"} e \code{"mean"} usam a
  mesma previsão nos dois.}
  \item{uncertainty, innovation, nboot}{Como em
  \code{\link{predict.garmaflex}()}.}
}
\value{Objeto \code{garma_accuracy} com \code{forecasts} (uma linha por
horizonte) e \code{overall} (MAE, RMSE, CRPS, escore logarítmico \code{LogS},
escore do intervalo \code{IS}, cobertura e largura média do intervalo).}
\description{
Por padrão, o MAE usa a mediana preditiva e o RMSE usa a média preditiva. O CRPS é
calculado sobre as trajetórias simuladas; menores valores são melhores. A
cobertura é a proporção de observações dentro do intervalo e deve ficar
próxima de \code{level}; em famílias discretas ela tende a ser maior. A
resposta em \code{newdata} é usada apenas nas métricas. Quando a média da
família não é finita, o CRPS e os erros baseados na média são \code{NA}.
}
\details{
\code{LogS} é menos o logaritmo da densidade (ou probabilidade) preditiva no
valor observado, estimada pela média das densidades condicionais das
trajetórias. É \code{Inf} se o valor observado estiver fora do suporte e
\code{NA} com \code{innovation = "residual"}, em que a distribuição preditiva
não tem densidade. Em famílias contínuas depende da unidade de medida.

Para um intervalo \eqn{[l, u]} de nível \eqn{1 - \alpha}, \code{IS} é
\eqn{(u - l) + (2 / \alpha)(l - y)_+ + (2 / \alpha)(y - u)_+}.
Nos dois casos, valores menores são melhores.
}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
garma_accuracy(fit, d[111:120, , drop = FALSE], nsim = 500, seed = 1)
}
