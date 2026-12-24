\name{DLS}
\alias{DLS}
\title{Famílias log-simétricas discretas para GARMA}
\usage{
DLS(kernel = c("normal", "t", "contaminated", "power", "bs", "bst"),
    df = 4, omega = 0.5, delta = 0.5, xi = -0.5, gamma = 0.5, estimate = NULL)
}
\arguments{
  \item{kernel}{Distribuição do gerador simétrico padrão: normal,
  t de Student, normal contaminada, exponencial-potência ou geradores
  Birnbaum--Saunders estendidos baseados na normal ou na t.}
  \item{df}{Graus de liberdade positivos dos geradores \code{"t"} e \code{"bst"}.}
  \item{omega, delta}{Peso e precisão relativa da componente contaminada,
  ambos em \eqn{(0, 1)}.}
  \item{xi}{Forma do gerador exponencial-potência, em \eqn{(-1, 1]}.}
  \item{gamma}{Parâmetro positivo dos geradores Birnbaum--Saunders.}
  \item{estimate}{Vetor de nomes dos parâmetros de forma a estimar.
  Com \code{NULL}, estima os parâmetros de forma do gerador, com exceção de
  \code{df}. Use \code{character(0)} para fixar todos.}
}
\description{
Constrói uma família de contagem para \code{\link{garma_fit}()} a partir
de uma variável latente positiva \eqn{X = \mu \exp(\sigma Z)} e da
discretização \eqn{Y = \lfloor X \rfloor}.
}
\value{Objeto de família discreta reconhecido por \code{\link{garma_fit}()}.}
\examples{
set.seed(1)
dados <- data.frame(y = floor(stats::rlnorm(100, log(30), 0.35)))
m <- garma_fit(y ~ 1, dados, family = DLS("normal"), ar_lags = 1, trace = FALSE)
head(fitted(m, type = "median"))
predict(m, h = 2, nsim = 100, seed = 1)
}
