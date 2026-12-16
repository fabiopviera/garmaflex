\name{garma_envelope}
\alias{garma_envelope}
\alias{plot.garma_envelope}
\title{Diagnóstico GARMA com envelopes simulados}
\usage{
garma_envelope(object, nsim = 199L, level = 0.95,
               type = c("half-normal", "normal", "both"),
               seed = NULL, plot = TRUE, show_out = FALSE)

\method{plot}{garma_envelope}(x, xlab = "Quantis teoricos",
                                ylab = NULL, main = NULL, ylim = NULL, ...,
                                show_out = isTRUE(x$show_out))
}
\arguments{
  \item{object}{Modelo convergente ajustado com \code{\link{garma_fit}()}.}
  \item{nsim}{Número de séries simuladas (inteiro \eqn{\ge 2}).}
  \item{level}{Nível do envelope ponto a ponto em \eqn{(0, 1)}.}
  \item{type}{Use \code{"half-normal"} para os resíduos em módulo,
  \code{"normal"} para preservar o sinal ou \code{"both"} para ambos.}
  \item{seed}{Semente opcional com restauração automática de \code{.Random.seed}.}
  \item{plot}{Se verdadeiro, desenha o gráfico.}
  \item{show_out}{Destaca em vermelho os pontos fora da banda e mostra a contagem.}
  \item{x}{Objeto retornado por \code{garma_envelope()}.}
  \item{xlab, ylab, main, ylim}{Rótulos, título e limites verticais opcionais.}
  \item{...}{Argumentos adicionais para o gráfico base.}
}
\description{
Compara os resíduos quantílicos ordenados com bandas geradas por bootstrap
paramétrico condicional e reajuste do modelo GARMA.
}
\value{Objeto da classe \code{garma_envelope}.}
\examples{
set.seed(41)
d <- data.frame(y = stats::rpois(100, 5))
m <- garma_fit(y ~ 1, d, family = "PO", ar_lags = 1, trace = FALSE)
env <- garma_envelope(m, type = "both", nsim = 9, seed = 123, plot = FALSE)
plot(env)
}
