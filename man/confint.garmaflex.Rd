\name{confint.garmaflex}
\alias{confint.garmaflex}
\title{Intervalos de confiança dos coeficientes}
\usage{
\method{confint}{garmaflex}(object, parm, level = 0.95,
        method = c("wald", "profile"), ...)
}
\arguments{
  \item{object}{Ajuste retornado por \code{\link{garma_fit}()}.}
  \item{parm}{Nomes ou posições dos coeficientes. O padrão usa todos.}
  \item{level}{Nível de confiança.}
  \item{method}{\code{"wald"} (padrão) usa a estimativa e o erro padrão;
  \code{"profile"} usa o perfil da log-verossimilhança condicional.}
  \item{...}{Não utilizado.}
}
\value{Matriz com os limites inferior e superior. Os parâmetros auxiliares
estão na escala do link, como em \code{coef()}; para os de link log, use
\code{exp()} nos limites. No perfil, se algum limite não for um cruzamento
regular do corte, a matriz traz o atributo \code{"status"}, descrito abaixo.}
\description{
Calcula intervalos de Wald ou por perfil de verossimilhança.
}
\details{
O limite por perfil é o valor do parâmetro em que a log-verossimilhança,
maximizada nos demais, fica \eqn{\chi^2_{1, level} / 2} abaixo do máximo. O
intervalo pode ser assimétrico e não depende da matriz de covariâncias, mas
exige vários ajustes por parâmetro.

O atributo \code{"status"} informa a situação de cada limite, sempre com aviso:
\itemize{
  \item \code{"cutoff"}: o corte foi atingido.
  \item \code{"boundary"}: o domínio do parâmetro termina antes do corte. O
  limite é a fronteira.
  \item \code{"not_reached"}: o perfil não atinge o corte, sinal de
  identificação fraca. O limite é \code{NA}.
  \item \code{"not_converged"}: um reajuste necessário não convergiu. O limite
  não é confiável.
}

Outro aviso aparece se for encontrado um máximo maior do
que o do ajuste; nesse caso, reajuste com \code{n_starts}. O perfil não impõe
raízes admissíveis e não está disponível para modelos com splines nem depois de
\code{\link{garma_update}()}.
}
\examples{
set.seed(1)
d <- data.frame(y = as.numeric(stats::arima.sim(list(ar = 0.5), 100)) + 10)
fit <- garma_fit(y ~ 1, d, ar_lags = 1, trace = FALSE)
confint(fit)
confint(fit, "ar1", method = "profile")
}
