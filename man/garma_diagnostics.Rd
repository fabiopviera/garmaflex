\name{garma_diagnostics}
\alias{garma_diagnostics}
\alias{print.garma_diagnostics}
\alias{garma_centiles}
\alias{garma_select}
\alias{print.garma_select}
\title{Diagnóstico de resíduos, curvas de centis e seleção de ordens GARMA}
\usage{
garma_diagnostics(object, lags = c(5L, 10L, 15L, 20L), lag.max = 20L,
                  seed = NULL, plot = TRUE,
                  type = c("quantile", "cox-snell"),
                  which = c("series", "acf", "pacf", "histogram", "qq", "pit",
                            "fitted", "acf-squared", "worm"))

garma_centiles(object, cent = c(5, 25, 50, 75, 95), plot = TRUE,
               xlab = "Time index (t)", ylab = "Response (y)",
               main = NULL, ...)

garma_select(formula, data, family = gamlss.dist::NO,
             ar_grid = list(integer(), 1L, 1:2),
             ma_grid = list(integer(), 1L, 1:2),
             criterion = c("AIC", "BIC", "AICc"),
             condition = NULL, refit_best = TRUE, trace = FALSE, ...,
             hessian = TRUE, ar_type = "centered")
}
\arguments{
  \item{object}{Modelo ajustado com \code{\link{garma_fit}()}.}
  \item{type}{Tipo de resíduo: quantílico ou Cox-Snell.}
  \item{which}{Vetor de nomes dos painéis a exibir. Ver \code{\link{plot_diagnostics}}.}
  \item{lags}{Vetor de defasagens para o teste de autocorrelação de Ljung--Box.}
  \item{lag.max}{Defasagem máxima para ACF e PACF dos resíduos.}
  \item{seed}{Semente opcional para reprodutibilidade dos resíduos quantílicos.}
  \item{plot}{Se verdadeiro, produz o gráfico correspondente.}
  \item{cent}{Percentuais em \eqn{(0, 100)} para as curvas de centis condicionais.}
  \item{xlab, ylab, main}{Rótulos e título opcionais do gráfico de centis.}
  \item{formula, data, family}{Especificação básica passada a \code{garma_fit()}.}
  \item{ar_grid, ma_grid}{Listas de vetores de defasagens AR e MA a comparar.}
  \item{ar_type}{Especificação AR a avaliar na seleção: \code{"centered"}
  (padrão), \code{"direct"} ou \code{c("centered", "direct")} para cruzar
  as duas especificações com todas as combinações de defasagens.
  O reajuste final preserva a escolha do candidato.}
  \item{criterion}{Critério de informação para ranquear os candidatos:
  \code{"AIC"}, \code{"BIC"} ou \code{"AICc"}.}
  \item{condition}{Período de condicionamento comum a toda a grade. Se
  \code{NULL}, usa o maior lag presente em \code{ar_grid} e \code{ma_grid}.}
  \item{refit_best}{Se verdadeiro, reajusta o melhor candidato elegível.}
  \item{hessian}{Calcula a inferência no reajuste final. A busca inicial
  usa \code{hessian = FALSE} nos modelos paramétricos; em modelos com splines usa a Hessiana para avaliar EDF. AICc não é utilizado em seleção com splines.}
  \item{trace}{Controla o traço de otimização durante a busca.}
  \item{...}{Argumentos adicionais repassados a \code{graphics::plot()} (em
  \code{garma_centiles}) ou a \code{garma_fit()} (em \code{garma_select}).}
}
\description{
Conjunto de ferramentas de diagnóstico e seleção de ordem para modelos GARMA:
\code{garma_diagnostics()} avalia momentos, ACF/PACF e Ljung--Box dos resíduos
quantílicos ou Cox-Snell, PIT, Q-Q, histograma, resíduos ao quadrado e gráficos individuais; \code{garma_centiles()} traça curvas de centis condicionais no
tempo e sua calibração empírica; \code{garma_select()} realiza busca em grade
sob condicionamento comum. A coluna \code{ar_type} identifica a
recursão de cada candidato. Quando ambas as escolhas são solicitadas,
candidatos sem termos AR são equivalentes e permanecem na tabela com
seus respectivos rótulos. A igualdade do condicionamento assegura
a comparação na mesma amostra efetiva.

Em \code{garma_centiles}, cada curva usa uma probabilidade por instante
efetivo e os respectivos valores de \code{mu}. Funções quantílicas escalares
podem ser avaliadas ponto a ponto. Com \code{KUM_Q(tau = 0.5)} ou
\code{UW_Q(tau = 0.5)}, a curva C50 coincide com o parâmetro ajustado.
Para outro \code{tau}, essa identidade vale no centil de ordem
\code{100 * tau}. A calibração usa a proporção de observações menores ou
iguais ao centil. Em distribuições discretas, empates afetam essa proporção.

Na tabela de seleção, \code{stable} exige que todas as raízes dos
polinômios AR e MA tenham módulo estritamente maior que um (critério
de admissibilidade polinomial, não garantia de estabilidade estocástica).
A coluna \code{eligible} exige também convergência e critério finito.
A coluna \code{max_score} é o maior escore normalizado no ponto final e deve
ficar próxima de zero; se a do modelo escolhido passar de \code{score_tol}, há
um aviso.
Os modelos elegíveis aparecem primeiro, em ordem crescente do critério.
Os demais permanecem na tabela para diagnóstico.
O reajuste verifica novamente a convergência e as raízes. Se falhar,
o próximo modelo elegível é considerado.
}
\value{Objetos das classes \code{garma_diagnostics}, \code{garma_centiles} ou
\code{garma_select}. Na seleção, \code{table} contém a grade,
\code{ar_types} as especificações avaliadas e \code{best}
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
