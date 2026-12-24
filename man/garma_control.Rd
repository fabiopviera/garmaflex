\name{garma_control}
\alias{garma_control}
\title{Opções técnicas de ajuste}
\usage{
garma_control(optimizer = c("nlminb", "optim"),
              method = c("BFGS", "Nelder-Mead", "CG"),
              optimizer_control = list(), hessian = TRUE,
              vcov_method = c("auto", "hessian", "opg", "sandwich"),
              score_tol = 0.01, trace = TRUE, trace_every = 25L,
              gradient = c("semianalytic", "numeric"), n_starts = 1L)
}
\arguments{
  \item{optimizer, method}{Otimizador e método de \code{optim}, como em
  \code{\link{garma_fit}()}.}
  \item{optimizer_control}{Lista de controles repassada ao otimizador.}
  \item{hessian, vcov_method, score_tol}{Opções de inferência, como em
  \code{\link{garma_fit}()}.}
  \item{trace, trace_every}{Acompanhamento do ajuste, como em
  \code{\link{garma_fit}()}.}
  \item{gradient}{\code{"semianalytic"} (padrão) usa a derivada exata da recursão e a
  derivada numérica da densidade; \code{"numeric"} deixa todas as derivadas a
  cargo do otimizador. O nome antigo \code{"exact"} equivale a
  \code{"semianalytic"} e ainda é aceito, com aviso. Não afeta o método Nelder-Mead, que não usa gradiente.}
  \item{n_starts}{Número de pontos iniciais, como em
  \code{\link{garma_fit}()}.}
}
\value{Objeto de classe \code{garma_control}, para o argumento \code{control}
de \code{\link{garma_fit}()}.}
\description{
Reúne em um objeto as opções de estimação, para reutilizá-las em vários
ajustes.
}
\examples{
cfg <- garma_control(optimizer = "optim", trace = FALSE)
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 100)) + 10)
fit <- garma_fit(y ~ 1, d, ar_lags = 1, control = cfg)
coef(fit)
}
