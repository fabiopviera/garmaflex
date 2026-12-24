\name{plot_forecast}
\alias{plot_forecast}
\title{Gráfico da previsão}
\usage{
plot_forecast(object, newdata = NULL, h = NULL, ..., last = 60L,
              observed = NULL, xlab = "t", ylab = "y", main = NULL)
}
\arguments{
  \item{object}{Ajuste retornado por \code{\link{garma_fit}()}.}
  \item{newdata, h}{Como em \code{\link{predict.garmaflex}()}.}
  \item{...}{Outros argumentos de \code{\link{predict.garmaflex}()}, como
  \code{level}, \code{seed}, \code{point} e \code{uncertainty}.}
  \item{last}{Número de observações do passado mostradas.}
  \item{observed}{Valores observados no período de previsão, opcionais.}
  \item{xlab, ylab, main}{Rótulos do gráfico.}
}
\value{A previsão de \code{\link{predict.garmaflex}()}, de forma invisível.}
\description{
Mostra o final da série, a previsão por simulação e o intervalo preditivo.
}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 120)) + 10)
fit <- garma_fit(y ~ 1, d[1:110, , drop = FALSE], ar_lags = 1, trace = FALSE)
plot_forecast(fit, h = 10, nsim = 500, seed = 1, observed = d$y[111:120])
}
