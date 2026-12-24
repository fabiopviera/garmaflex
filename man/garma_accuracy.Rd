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
horizonte) e \code{overall} (MAE, RMSE, CRPS, cobertura e largura média do
intervalo).}
\description{
Por padrão, o MAE usa a mediana preditiva e o RMSE usa a média preditiva. O CRPS é
calculado sobre as trajetórias simuladas; menores valores são melhores. A
cobertura é a proporção de observações dentro do intervalo e deve ficar
próxima de \code{level}; em famílias discretas ela tende a ser maior. A
resposta em \code{newdata} é usada apenas nas métricas. Quando a média da
família não é finita, o CRPS e os erros baseados na média são \code{NA}.
}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
garma_accuracy(fit, d[111:120, , drop = FALSE], nsim = 500, seed = 1)
}
