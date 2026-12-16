\name{garma_diagnostics}
\alias{garma_diagnostics}
\alias{print.garma_diagnostics}
\alias{garma_centiles}
\alias{garma_select}
\alias{print.garma_select}
\title{Diagnóstico de resíduos, curvas de centis e seleção de ordens GARMA}
\usage{
garma_diagnostics(object, lags = c(5L, 10L, 15L, 20L), lag.max = 20L,
                  seed = NULL, plot = TRUE)

garma_centiles(object, cent = c(5, 25, 50, 75, 95), plot = TRUE,
               xlab = "Indice temporal (t)", ylab = "Resposta (y)",
               main = NULL, ...)

garma_select(formula, data, family = gamlss.dist::NO,
             ar_grid = list(integer(), 1L, 1:2),
             ma_grid = list(integer(), 1L, 1:2),
             criterion = c("AIC", "BIC", "AICc"),
             condition = NULL, refit_best = TRUE, trace = FALSE, ...,
             hessian = TRUE)
}
\arguments{
  \item{object}{Modelo ajustado com \code{\link{garma_fit}()}.}
  \item{lags}{Vetor de defasagens para o teste de autocorrelação de Ljung--Box.}
  \item{lag.max}{Defasagem máxima para ACF e PACF dos resíduos.}
  \item{seed}{Semente opcional para reprodutibilidade dos resíduos quantílicos.}
  \item{plot}{Se verdadeiro, produz o gráfico correspondente.}
  \item{cent}{Percentuais em \eqn{(0, 100)} para as curvas de centis condicionais.}
  \item{xlab, ylab, main}{Rótulos e título opcionais do gráfico de centis.}
  \item{formula, data, family}{Especificação básica passada a \code{garma_fit()}.}
  \item{ar_grid, ma_grid}{Listas de vetores de defasagens AR e MA a comparar.}
  \item{criterion}{Critério de informação para ranquear os candidatos:
  \code{"AIC"}, \code{"BIC"} ou \code{"AICc"}.}
  \item{condition}{Período de condicionamento comum a toda a grade. Se
  \code{NULL}, usa o maior lag presente em \code{ar_grid} e \code{ma_grid}.}
  \item{refit_best}{Se verdadeiro, reajusta o melhor candidato elegível.}
  \item{hessian}{Calcula a inferência no reajuste final. A busca inicial
  sempre usa \code{hessian = FALSE}.}
  \item{trace}{Controla o traço de otimização durante a busca.}
  \item{...}{Argumentos adicionais repassados a \code{graphics::plot()} (em
  \code{garma_centiles}) ou a \code{garma_fit()} (em \code{garma_select}).}
}
\description{
Conjunto de ferramentas de diagnóstico e seleção de ordem para modelos GARMA:
\code{garma_diagnostics()} avalia momentos, ACF/PACF e Ljung--Box dos resíduos
quantílicos; \code{garma_centiles()} traça curvas de centis condicionais no
tempo e sua calibração empírica; \code{garma_select()} realiza busca em grade
sob condicionamento comum.

Em \code{garma_centiles}, cada curva usa uma probabilidade por instante
efetivo e os respectivos valores de \code{mu}. Funções quantílicas escalares
podem ser avaliadas ponto a ponto. Com \code{KUM_Q(tau = 0.5)} ou
\code{UW_Q(tau = 0.5)}, a curva C50 coincide com o parâmetro ajustado.
Para outro \code{tau}, essa identidade vale no centil de ordem
\code{100 * tau}. A calibração usa a proporção de observações menores ou
iguais ao centil. Em distribuições discretas, empates afetam essa proporção.

Na tabela de seleção, \code{stable} exige que todas as raízes dos
polinômios AR e MA tenham módulo estritamente maior que um.
A coluna \code{eligible} exige também convergência e critério finito.
Os modelos elegíveis aparecem primeiro, em ordem crescente do critério.
Os demais permanecem na tabela para diagnóstico.
O reajuste verifica novamente a convergência e as raízes. Se falhar,
o próximo modelo elegível é considerado.
}
\value{Objetos das classes \code{garma_diagnostics}, \code{garma_centiles} ou
\code{garma_select}. Na seleção, \code{table} contém a grade e \code{best}
contém o modelo reajustado. Se \code{refit_best = FALSE} ou nenhum candidato
puder ser escolhido, \code{best} é \code{NULL}. No segundo caso, a tentativa
de reajuste emite um aviso.}
\examples{
set.seed(12)
d <- data.frame(y = stats::rnorm(120))
sel <- garma_select(y ~ 1, d, family = "NO",
                    ar_grid = list(integer(), 1L),
                    ma_grid = list(integer(), 1L))
sel
garma_diagnostics(sel$best, plot = FALSE)
garma_centiles(sel$best, plot = FALSE)$calibration
}
