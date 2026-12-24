\name{predict.garmaflex}
\alias{predict.garmaflex}
\alias{simulate.garmaflex}
\title{Previsões GARMA com origem fixa por plug-in ou simulação}
\usage{
\method{predict}{garmaflex}(object, newdata = NULL, h = NULL, nsim = 2000L,
        level = 0.95, seed = NULL, ...,
        point = c("auto", "mean", "median"),
        method = c("simulation", "plugin"),
        uncertainty = c("none", "parameters", "bootstrap"),
        innovation = c("model", "residual"), nboot = 200L)

\method{simulate}{garmaflex}(object, nsim = 1L, seed = NULL, newdata = NULL,
         h = NULL, ..., uncertainty = c("none", "parameters", "bootstrap"),
         innovation = c("model", "residual"), nboot = 200L)
}
\arguments{
  \item{object}{Ajuste produzido por \code{\link{garma_fit}()}.}
  \item{newdata}{Dados futuros em ordem temporal, incluindo covariáveis (também
  as de \code{param_formula}, exceto no plug-in, que só usa \code{mu}) e
  termos de \code{offset} exigidos pela fórmula. A falta de uma covariável do
  modelo é um erro.}
  \item{h}{Horizonte inteiro positivo. Com \code{newdata}, deve coincidir
  com o número de linhas. Sem covariáveis, o padrão é um passo.}
  \item{nsim}{Número de trajetórias independentes.}
  \item{level}{Cobertura nominal do intervalo preditivo central, entre zero e um.}
  \item{seed}{Semente opcional para simulação. O estado anterior do gerador
  é restaurado na saída.}
  \item{...}{Reservado para compatibilidade com os métodos genéricos.}
  \item{point}{Resumo das trajetórias a cada horizonte. O padrão \code{"auto"}
  usa a mediana se a família declarar uma função de mediana ou se a média não
  for finita, e a média nos demais casos. A finitude é verificada em
  \code{\link{DLS}()}, nas famílias \code{TF}, \code{GT}, \code{PARETO2},
  \code{PARETO2o}, \code{IGAMMA} e \code{GB2} e nas criadas com
  \code{mean_finite}; nas outras, cabe ao usuário.}
  \item{method}{\code{"simulation"} (padrão, também aceita \code{"simulate"})
  ou \code{"plugin"}. Informe pelo nome.}
  \item{uncertainty}{Incerteza dos parâmetros. \code{"none"} (padrão) mantém as
  estimativas fixas; \code{"parameters"} sorteia de uma normal com a matriz de
  covariâncias do ajuste; \code{"bootstrap"} reestima o modelo em séries
  simuladas e corrige o viés das reestimativas.}
  \item{innovation}{\code{"model"} (padrão) sorteia da distribuição ajustada;
  \code{"residual"} reamostra os resíduos PIT do ajuste e aplica a função
  quantil.}
  \item{nboot}{Número de reestimações com \code{uncertainty = "bootstrap"}.}
}
\description{
Propaga o estado filtrado até o horizonte desejado, preservando a especificação \code{ar_type}
do ajuste original e usando apenas a informação disponível na origem.
}
\details{
Com \code{method = "plugin"}, a recursão mantém os erros históricos,
substitui \eqn{y_t} futuro por \eqn{\mu_t = g^{-1}(\eta_t)} e \eqn{z_t} futuro
por \code{lag_transform} aplicada a \eqn{\mu_t}, quando uma defasagem a usa. Assim, as inovações futuras valem zero nas
duas escalas MA. Não há sorteios nem intervalos preditivos.
Os argumentos \code{point}, \code{level}, \code{seed} e \code{nsim}
só se aplicam à simulação.

Quando \code{ar_type="centered"}, a parcela AR futura utiliza
\eqn{z_{t-i}-b_{t-i}}; quando \code{ar_type="direct"}, utiliza
\eqn{z_{t-i}}. A escolha do ajuste é mantida também quando as
covariáveis futuras variam; não é um argumento de \code{predict()}.

Na simulação, cada nova resposta alimenta os passos seguintes da trajetória.
Os limites são quantis empíricos por horizonte, do tipo 1 para famílias
discretas e do tipo 7 para as demais. Mesmo quando \code{mu} parametriza a
mediana condicional, em vários passos a previsão plug-in pode diferir da
mediana preditiva obtida a partir das trajetórias.

Com \code{uncertainty = "none"}, os intervalos ignoram o erro de estimação e
tendem a ser estreitos em séries curtas. Nas outras opções, cada trajetória usa
um conjunto de parâmetros, e o estado do modelo é recalculado sobre a série
observada. Conjuntos inválidos são descartados, assim como os que têm raízes
não admissíveis quando as do ajuste são admissíveis.
\code{"parameters"} exige uma matriz de covariâncias válida, isto é, um ajuste
com \code{hessian = TRUE}. \code{"bootstrap"} não a usa, mas ajusta o modelo
\code{nboot} vezes; as \code{nsim} trajetórias são divididas entre as réplicas.
Em ajustes com splines, a penalização permanece fixa.

Em séries curtas, a estimação tende a subestimar a dependência e a dispersão, e
as reestimativas do bootstrap repetem esse viés. Por isso, cada uma é deslocada
em menos duas vezes o viés médio observado nas réplicas, na escala dos
coeficientes. Se o modelo resultante for inválido, a correção é reduzida em
passos de 10\%.

Em um estudo de simulação com um modelo Gama AR(1) e séries de 40, 80 e 200
observações, a combinação de \code{uncertainty = "bootstrap"} com
\code{innovation = "residual"} teve, em média, a cobertura mais próxima da
nominal. O estudo cobriu um único modelo; não garante o mesmo em outros casos.

Com \code{innovation = "residual"}, a dependência da distribuição escolhida é
menor, mas o conjunto de choques possíveis se limita aos \code{nobs(object)}
resíduos do ajuste. A família precisa ter função quantil ou ser discreta. As
duas opções podem ser combinadas.

Em \code{\link{UO_A}()}, \code{\link{UO_B}()}, \code{\link{UW_Q}()} e
\code{\link{KUM_Q}()}, a inversão de probabilidades interiores pode arredondar
para zero ou um. Apenas esses resultados são movidos para o número de ponto
flutuante vizinho no suporte aberto, sem novo sorteio. Os quantis nos níveis
zero e um permanecem exatos. As observações de treino devem estar em
\eqn{(0,1)}.
}
\value{
\code{simulate()} devolve uma matriz de dimensão \code{h} por \code{nsim}.
\code{predict()} devolve um data frame com \code{h}, \code{mu} e \code{eta}
no método plug-in. Na simulação as colunas são \code{h}, \code{mean} ou
\code{median}, \code{lower} e \code{upper}.
}
\examples{
set.seed(40)
fam <- KUM_Q()
d <- data.frame(y = rKUM_Q(180, mu = 0.5, phi = 2))
fit <- garma_fit(y ~ 1, d, family = fam, ar_lags = 1:2, trace = FALSE)
plug <- predict(fit, h = 10, method = "plugin")
sim <- predict(fit, h = 10, method = "simulation", point = "median",
               nsim = 100, seed = 2026)
data.frame(h = plug$h, mu = plug$mu, mediana = sim$median)
predict(fit, h = 3, nsim = 100, seed = 1, uncertainty = "parameters")
predict(fit, h = 3, nsim = 100, seed = 1, innovation = "residual")
}
