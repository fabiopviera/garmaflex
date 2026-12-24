\name{garma_fit}
\alias{garma_fit}
\title{Ajusta um modelo GARMA com defasagens selecionadas}
\usage{
garma_fit(formula, data, family = gamlss.dist::NO, ar_lags = integer(),
          ma_lags = integer(), condition = NULL, zero = 0.1,
          lag_transform = NULL, distribution = list(),
          ma_init = c("regression", "zero_error", "baseline", "backcast", "garmafit"),
          ma_scale = c("predictor", "response"), start = NULL,
          optimizer = c("nlminb", "optim"), control = list(),
          hessian = TRUE, trace = TRUE,
          vcov_method = c("auto", "hessian", "opg", "sandwich"),
          score_tol = 0.01, trace_every = 25L,
          method = c("BFGS", "Nelder-Mead", "CG"), sp = 1, knots = NULL,
          ar_type = c("centered", "direct"), n_starts = 1L,
          param_formula = NULL)
}
\arguments{
  \item{formula}{Fórmula de regressão para o preditor de \code{mu}. A resposta
  não pode aparecer entre os regressores; para valores passados, use
  \code{ar_lags}.
  Aceita termos usuais de \code{model.matrix()}, \code{offset()} e splines univariadas \code{s(x, k = 8, bs = "tp")}.}
  \item{data}{Data frame em ordem cronológica, em intervalos regulares, com
  resposta numérica univariada e sem valores ausentes.}
  \item{family}{Nome exportado por \pkg{gamlss.dist}, construtor de família,
  objeto \code{gamlss.family}, objeto compatível \code{gamlss2.family} (ver \code{\link{as_garma_family}}), \code{\link{DLS}()}, \code{\link{KUM_Q}()} ou
  família própria criada com \code{\link{garma_family}()}.}
  \item{ar_lags, ma_lags}{Vetores de defasagens inteiras positivas. Vetor vazio
  indica ausência do componente. As demais defasagens têm coeficiente zero.}
  \item{ar_type}{Especificação da parcela autorregressiva:
    \code{"centered"} (padrão histórico) subtrai o preditor sistemático
    defasado da observação transformada; \code{"direct"} utiliza
    diretamente a observação transformada. Independe de \code{ma_init}
    e \code{ma_scale}.}
  \item{condition}{Número de observações iniciais que condicionam a
  verossimilhança. O padrão é a maior defasagem, ou zero no modelo estático.}
  \item{zero}{Constante em \eqn{(0, 1)} aplicada antes do log da observação para
  famílias discretas com link log.}
  \item{lag_transform}{Função vetorizada aplicada à resposta para obter a
  observação na escala da recursão. Por padrão usa o link de \code{mu}, com
  tratamento do zero em contagens com link log. A escolha cabe ao usuário
  quando \code{mu} não está na escala da resposta. Em \code{LOGNO}, por
  exemplo, o link é a identidade, mas \code{mu} é a média de \eqn{\log Y}; com
  termos AR ou MA, use \code{lag_transform = log}.}
  \item{distribution}{Lista opcional de funções \code{d}, \code{p}, \code{r},
  \code{q}, \code{p_left} e \code{score} para sobrescrever ou complementar a família.}
  \item{ma_init}{Inicialização no trecho condicionado. O padrão
  \code{"regression"} da versão 0.2.2 usa \eqn{\eta_t=b_t} e
  \eqn{\mu_t=g^{-1}(b_t)}. Os nomes \code{"baseline"} e \code{"backcast"}
  designam a mesma regra. Para reproduzir o padrão da versão 0.3.0, indique
  \code{"zero_error"}, que fixa as inovações iniciais em zero na escala
  escolhida. \code{"garmafit"} fixa \eqn{\eta_t=0} no trecho condicionado.
  Com \code{ma_scale = "predictor"}, isso reproduz a inicialização do
  filtro recursivo de \code{gamlss.util::garmaFit()} e implica
  \eqn{e_t=z_t} no trecho inicial. Em \code{"response"}, a mesma regra
  usa \eqn{\mu_t=g^{-1}(0)}.}
  \item{ma_scale}{Escala da inovação MA. Em \code{"predictor"} (padrão),
  \eqn{e_t=z_t-\eta_t}. Em \code{"response"}, \eqn{e_t=y_t-\mu_t}.}
  \item{start}{Valores iniciais opcionais na ordem regressão, AR, MA e
  parâmetros auxiliares na escala dos links. Se nomeado, use os nomes de
  \code{coef()}.}
  \item{optimizer}{Função de otimização: \code{"nlminb"} (padrão) ou
  \code{"optim"}. A forma antiga \code{"Nelder-Mead"} ainda é aceita, com aviso.}
  \item{method}{Algoritmo de \code{optim}: BFGS (padrão), Nelder-Mead ou CG.
  Sem efeito com \code{optimizer = "nlminb"}.}
  \item{sp}{Parâmetro de suavização fixo não negativo, escalar ou vetor
  seguindo a ordem das matrizes de penalidade dos termos. \code{sp = 0}
  ajusta uma base sem penalidade. Não há estimação automática de sp.}
  \item{knots}{Lista opcional de nós passada a \code{mgcv::smoothCon}.}
  \item{control}{Lista de controles para o otimizador escolhido, ou um objeto
  criado por \code{\link{garma_control}()}. No segundo caso, argumentos
  informados diretamente em \code{garma_fit()} têm precedência.}
  \item{hessian}{Calcula os diagnósticos de inferência e as covariâncias
  disponíveis. Com \code{FALSE}, calcula apenas as estimativas pontuais.}
  \item{trace}{\code{TRUE} (ou \code{"compact"}) exibe o progresso em duas
  colunas (iteração e log-verossimilhança); \code{"full"} usa o traço nativo
  do otimizador; \code{FALSE} (ou \code{"none"}) desliga o traço.}
  \item{vcov_method}{Método de covariância selecionado: \code{"auto"},
  \code{"hessian"}, \code{"opg"} ou \code{"sandwich"}.}
  \item{score_tol}{Limite para a maior norma do escore normalizado.}
  \item{trace_every}{Intervalo de iterações exibidas no modo compacto.}
  \item{n_starts}{Número de pontos iniciais, de 1 a 5. O primeiro é o padrão ou
  \code{start}; os outros mudam os coeficientes AR e MA. Fica o maior máximo
  entre os ajustes convergidos e com raízes admissíveis, e a comparação é
  guardada em \code{fit$starts}, com a log-verossimilhança e o escore final de
  cada ponto (e o valor penalizado, nos modelos com splines). Útil quando AR e MA têm sinais opostos, caso em
  que há ótimos locais. O tempo cresce com o número de pontos. Não tem efeito
  sem termos AR ou MA.}
  \item{param_formula}{Lista nomeada de fórmulas de um lado só, com regressores
  para os demais parâmetros da distribuição, como
  \code{list(sigma = ~ x1, nu = ~ x2)}. Os parâmetros ausentes da lista são
  constantes. Aceita só termos lineares, sem \code{s()} nem \code{offset()}.}
}
\description{
Ajusta por máxima verossimilhança condicional um modelo GARMA com dinâmica no
parâmetro \code{mu} da distribuição condicional. Os demais parâmetros são
constantes ou têm regressores, sempre na escala dos seus links. Para splines, maximiza a verossimilhança condicional menos a penalidade quadrática fixa.
}
\details{
\subsection{Especificações da recursão autorregressiva}{
Seja \eqn{b_t} a parte sistemática na escala do preditor (incluindo
regressão linear, offset e bases suaves), \eqn{z_t=h(Y_t)} a resposta
transformada pela função \code{lag_transform} ou pelo padrão da família,
e \eqn{\mu_t=g^{-1}(\eta_t)}. A recursão geral é
\deqn{
\eta_t=b_t+\sum_{i\in\mathcal{A}}\phi_i(z_{t-i}-\kappa b_{t-i})
+\sum_{j\in\mathcal{M}}\theta_j e_{t-j}.
}
Os conjuntos de defasagens \eqn{\mathcal{A}} e \eqn{\mathcal{M}} são
especificados em \code{ar_lags} e \code{ma_lags}.
\eqn{\kappa=1} corresponde a \code{ar_type="centered"}, a recursão
GARMA convencional do pacote, e \eqn{\kappa=0} corresponde a
\code{ar_type="direct"}. O indicador é fixado pelo usuário, não
estimado; a dimensão dos coeficientes e os links não mudam.

Sem termos AR, ambas as escolhas são idênticas. Com apenas intercepto
constante, a relação entre os interceptos é
\eqn{b_{direct}=b_{centered}(1-\sum_i\phi_i)}; a equivalência
das trajetórias exige estados e inovações iniciais compatíveis.
A inicialização por regressão, por exemplo, pode produzir estados
iniciais diferentes após essa transformação. Com covariáveis,
offsets ou bases suaves variáveis no tempo, em geral as duas
especificações não são equivalentes.

Na recursão direta, efeitos do preditor sistemático podem se propagar
pela parcela AR; os coeficientes e efeitos suaves não são necessariamente
efeitos marginais totais. Sob uma trajetória determinística AR(1)
com \eqn{z_t=\eta_t} e inovações nulas, uma alteração permanente
unitária de covariável com coeficiente \eqn{\gamma} tem efeito de
equilíbrio \eqn{\gamma/(1-\phi_1)} na configuração direta
(para \eqn{|\phi_1|<1}) e \eqn{\gamma} na centrada.
Isso não constitui uma afirmação sobre causalidade nem sobre a média
preditiva de um modelo não gaussiano.

A opção é guardada em \code{fit$ar_type} e exibida por
\code{print()} e \code{summary()}. Previsão, simulação, envelopes
e reajustes reutilizam a opção. Objetos de versões anteriores sem
esse campo são interpretados como \code{"centered"}.
Os polinômios AR e MA e suas raízes permanecem os mesmos; a condição
de raízes fora do círculo unitário é um diagnóstico de admissibilidade
polinomial e não uma prova geral de estacionariedade ou invertibilidade
estocástica para modelos não gaussianos ou com recursões não lineares.
}

\subsection{Inferência e métodos}{

Os métodos S3 disponíveis para objetos \code{garmaflex} incluem \code{coef()},
\code{vcov()}, \code{summary()}, \code{print()}, \code{logLik()}, \code{AIC()},
\code{BIC()}, \code{nobs()}, \code{fitted()}, \code{residuals()},
\code{formula()}, \code{model.matrix()}, \code{\link{simulate.garmaflex}()} e \code{\link{predict.garmaflex}()}.
Para \code{\link{UO_B}()}, os coeficientes e a matriz de covariância
mantêm a escala logarítmica de alpha. O resumo também disponibiliza
\code{extra_inference}, com estimativa de alpha, erro padrão pelo
método delta e intervalo de Wald de 95\% obtido por transformação
da escala logarítmica (quando a covariância estiver disponível).

\code{fitted(fit, type = c("mu", "link", "median"))} (ou o nome de outro
parâmetro, como \code{type = "sigma"}) retorna \code{NA} nos
primeiros \code{condition} instantes, mantendo alinhamento exato com
\code{residuals(fit)}. \code{residuals(fit, type = c("quantile", "cox-snell",
"response", "link", "pit"), seed = NULL)} oferece resíduos quantílicos aleatorizados
(padrão), resíduos de Cox--Snell (\eqn{-\log(1 - u_t)}), resíduos brutos na
escala da resposta, inovações na escala do preditor e PIT condicionais aleatorizados.


Com \code{param_formula}, um parâmetro \eqn{\vartheta} da distribuição segue
\eqn{g_\vartheta(\vartheta_t) = w_t^\top \gamma}, sem termos AR ou MA, e
\eqn{\mu_t} mantém a dinâmica GARMA. Os coeficientes aparecem em \code{coef()}
com nomes como \code{sigma:(Intercept)} e \code{sigma:x1}; um parâmetro
constante aparece como \code{link:sigma}. Em \code{start}, siga a ordem de
\code{coef()}. Uma família precisa ter \code{d}, \code{p} e \code{q}
vetorizadas nesse parâmetro.

Para termos \code{s()}, a base é construída com \code{mgcv::smoothCon} e
restrições de centragem absorvidas. O ajuste usa a mesma recursão do modelo
paramétrico e minimiza \eqn{-\ell + b^\top P b/2}.
A matriz \eqn{P} penaliza somente os coeficientes de spline. O gradiente
auditado é o da função penalizada; as contribuições individuais permanecem
não penalizadas. A Hessiana é verificada em dois tamanhos de passo, com
checagem de positividade e condicionamento. A sua inversa é uma medida de
incerteza de curvatura penalizada, condicional a sp fixo, não a matriz de
covariância clássica de máxima verossimilhança. A opção sandwich usa
\eqn{H_p^{-1} J H_p^{-1}}, em que J é a soma dos produtos externos dos
escores individuais; pressupõe uma estrutura apropriada de dependência dos
escores. OPG inversa não é usada como covariância do ajuste penalizado.
Os graus efetivos aproximados são \eqn{\mathrm{tr}(I-H_p^{-1}P)}.
AIC/BIC utilizam EDF quando a curvatura é validada; caso contrário retornam
NA. AICc clássico é restrito aos ajustes não penalizados.
As bases admitem termos univariados numéricos, sem by, id compartilhado ou
produtos tensoriais. Splines só são aceitas no preditor de \code{mu}. Intervalos
de spline são pontuais e condicionais a sp; não são bandas simultâneas.

}
}
\value{Objeto de classe \code{garmaflex} contendo coeficientes, covariância,
log-verossimilhança, estado filtrado, \code{ar_type}, raízes AR/MA e diagnósticos de inferência.}
\examples{
set.seed(110)
d <- data.frame(y = stats::rpois(160, 5), tempo = seq_len(160) / 160)
fit <- garma_fit(y ~ tempo, d, family = gamlss.dist::PO(), ar_lags = 1, trace = FALSE)
summary(fit)
# Alternativa direta usando o mesmo condicionamento.
fit_direct <- garma_fit(y ~ tempo, d, family = "PO", ar_lags = 1,
                        ar_type = "direct", trace = FALSE)
AIC(fit, fit_direct)
head(residuals(fit, type = "cox-snell", seed = 1))
predict(fit, data.frame(tempo = c(161, 162) / 160), nsim = 100, seed = 1)

# Dispersão explicada por um regressor.
d$x <- stats::rnorm(160)
d$w <- stats::rnorm(160, mean = 3, sd = exp(-0.5 + 0.4 * d$x))
fit_sigma <- garma_fit(w ~ 1, d, ar_lags = 1, param_formula = list(sigma = ~ x),
                       trace = FALSE)
coef(fit_sigma)
predict(fit_sigma, data.frame(x = c(-1, 1)), nsim = 200, seed = 1)
}
