\name{garma_cv}
\alias{garma_cv}
\title{Validação de previsões com origem móvel}
\usage{
garma_cv(formula, data, ..., initial, h = 1L, step = 1L,
         window = c("expanding", "sliding"), level = 0.95,
         nsim = 2000L, seed = NULL, hessian = FALSE, trace = FALSE,
         point = c("optimal", "median", "mean"), refit = TRUE,
         uncertainty = c("none", "parameters", "bootstrap"),
         innovation = c("model", "residual"), nboot = 200L)
}
\arguments{
  \item{formula}{Fórmula do modelo.}
  \item{data}{Série em ordem temporal.}
  \item{...}{Argumentos de \code{\link{garma_fit}()}, como \code{family},
  \code{ar_lags} e \code{ma_lags}.}
  \item{initial}{Número de observações do primeiro ajuste.}
  \item{h}{Horizonte de previsão.}
  \item{step}{Avanço da origem a cada repetição.}
  \item{window}{\code{"expanding"} usa todo o passado; \code{"sliding"} mantém
  sempre \code{initial} observações.}
  \item{level}{Nível do intervalo preditivo.}
  \item{nsim}{Número de trajetórias simuladas por origem.}
  \item{seed}{Semente opcional.}
  \item{hessian, trace}{Repassados ao ajuste. A matriz Hessiana não é
  necessária para prever, exceto com \code{uncertainty = "parameters"}, caso em
  que o padrão passa a ser \code{TRUE}.}
  \item{point}{Previsão pontual do MAE e do RMSE, como em
  \code{\link{garma_accuracy}()}.}
  \item{refit}{Com \code{FALSE}, ajusta o modelo uma vez, nas primeiras
  \code{initial} observações, e só atualiza o estado nas demais origens. Exige
  \code{window = "expanding"} e não aceita \code{uncertainty = "bootstrap"}.}
  \item{uncertainty, innovation, nboot}{Como em
  \code{\link{predict.garmaflex}()}.}
}
\value{Objeto \code{garma_accuracy} com \code{forecasts}, \code{overall},
\code{by_horizon}, \code{origins} e \code{failures}.}
\description{
Ajusta o modelo até uma origem, prevê \code{h} passos, avança \code{step}
observações e repete. As métricas são as de \code{\link{garma_accuracy}()}.
Origens em que o ajuste falha ou não converge ficam em \code{failures} e não
entram nas médias; ao comparar modelos, confira se as origens são as mesmas.
}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
garma_cv(y ~ 1, d, ar_lags = 1, initial = 100, h = 3, step = 5,
         nsim = 500, seed = 1)
}
