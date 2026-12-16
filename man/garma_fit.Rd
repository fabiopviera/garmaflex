\name{garma_fit}
\alias{garma_fit}
\title{Ajusta um modelo GARMA com defasagens selecionadas}
\usage{
garma_fit(formula, data, family = gamlss.dist::NO, ar_lags = integer(),
          ma_lags = integer(), condition = NULL, zero = 0.1,
          lag_transform = NULL, distribution = list(),
          ma_init = c("regression", "zero_error", "baseline", "backcast"),
          ma_scale = c("predictor", "response"), start = NULL,
          optimizer = c("nlminb", "optim", "Nelder-Mead"), control = list(),
          hessian = TRUE, trace = TRUE,
          vcov_method = c("auto", "hessian", "opg", "sandwich"),
          score_tol = 0.01, trace_every = 25L)
}
\arguments{
  \item{formula}{Fórmula de regressão para o preditor de \code{mu}.
  Aceita termos usuais de \code{model.matrix()} e \code{offset()}.}
  \item{data}{Data frame em ordem cronológica, em intervalos regulares, com
  resposta numérica univariada e sem valores ausentes.}
  \item{family}{Nome exportado por \pkg{gamlss.dist}, construtor de família,
  objeto \code{gamlss.family}, \code{\link{DLS}()}, \code{\link{KUM_Q}()} ou
  família própria criada com \code{\link{garma_family}()}.}
  \item{ar_lags, ma_lags}{Vetores de defasagens inteiras positivas. Vetor vazio
  indica ausência do componente. As demais defasagens têm coeficiente zero.}
  \item{condition}{Número de observações iniciais que condicionam a
  verossimilhança. O padrão é a maior defasagem, ou zero no modelo estático.}
  \item{zero}{Constante em \eqn{(0, 1)} aplicada antes do log da observação para
  famílias discretas com link log.}
  \item{lag_transform}{Função vetorizada aplicada à resposta para obter a
  observação na escala da recursão. Por padrão usa o link de \code{mu}, com
  tratamento do zero em contagens com link log.}
  \item{distribution}{Lista opcional de funções \code{d}, \code{p}, \code{r},
  \code{q}, \code{p_left} e \code{score} para sobrescrever ou complementar a família.}
  \item{ma_init}{Inicialização no trecho condicionado. O padrão
  \code{"regression"} da versão 0.2.2 usa \eqn{\eta_t=b_t} e
  \eqn{\mu_t=g^{-1}(b_t)}. Os nomes \code{"baseline"} e \code{"backcast"}
  designam a mesma regra. Para reproduzir o padrão da versão 0.3.0, indique
  \code{"zero_error"}, que fixa as inovações iniciais em zero na escala escolhida.}
  \item{ma_scale}{Escala da inovação MA. Em \code{"predictor"} (padrão),
  \eqn{e_t=z_t-\eta_t}. Em \code{"response"}, \eqn{e_t=y_t-\mu_t}.}
  \item{start}{Valores iniciais opcionais na ordem regressão, AR, MA e
  parâmetros auxiliares na escala dos links. Se nomeado, use os nomes de
  \code{coef()}.}
  \item{optimizer}{\code{"nlminb"}, \code{"optim"} (BFGS) ou \code{"Nelder-Mead"}.}
  \item{control}{Lista de controles para o otimizador escolhido.}
  \item{hessian}{Calcula os diagnósticos de inferência e as covariâncias
  disponíveis. Com \code{FALSE}, calcula apenas as estimativas pontuais.}
  \item{trace}{\code{TRUE} (ou \code{"compact"}) exibe o progresso em duas
  colunas (iteração e log-verossimilhança); \code{"full"} usa o traço nativo
  do otimizador; \code{FALSE} (ou \code{"none"}) desliga o traço.}
  \item{vcov_method}{Método de covariância selecionado: \code{"auto"},
  \code{"hessian"}, \code{"opg"} ou \code{"sandwich"}.}
  \item{score_tol}{Limite para a maior norma do escore normalizado.}
  \item{trace_every}{Intervalo de iterações exibidas no modo compacto.}
}
\description{
Ajusta por máxima verossimilhança condicional um modelo GARMA com dinâmica no
parâmetro \code{mu} da distribuição condicional e parâmetros auxiliares
constantes estimados em seus respectivos links.
}
\details{
Os métodos S3 disponíveis para objetos \code{garmaflex} incluem \code{coef()},
\code{vcov()}, \code{summary()}, \code{print()}, \code{logLik()}, \code{AIC()},
\code{BIC()}, \code{nobs()}, \code{fitted()}, \code{residuals()},
\code{formula()}, \code{model.matrix()}, \code{\link{simulate.garmaflex}()} e \code{\link{predict.garmaflex}()}.

\code{fitted(fit, type = c("mu", "link", "median"))} retorna \code{NA} nos
primeiros \code{condition} instantes, mantendo alinhamento exato com
\code{residuals(fit)}. \code{residuals(fit, type = c("quantile", "cox-snell",
"response", "link"), seed = NULL)} oferece resíduos quantílicos aleatorizados
(padrão), resíduos de Cox--Snell (\eqn{-\log(1 - u_t)}), resíduos brutos na
escala da resposta e inovações na escala do preditor.
}
\value{Objeto de classe \code{garmaflex} contendo coeficientes, covariância,
log-verossimilhança, estado filtrado, raízes AR/MA e diagnósticos de inferência.}
\examples{
set.seed(110)
d <- data.frame(y = stats::rpois(160, 5), tempo = seq_len(160) / 160)
fit <- garma_fit(y ~ tempo, d, family = gamlss.dist::PO(), ar_lags = 1, trace = FALSE)
summary(fit)
head(residuals(fit, type = "cox-snell", seed = 1))
predict(fit, data.frame(tempo = c(161, 162) / 160), nsim = 100, seed = 1)
}
