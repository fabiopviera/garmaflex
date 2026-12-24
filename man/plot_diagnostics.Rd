\name{plot_diagnostics}
\alias{plot_diagnostics}
\alias{plot.garmaflex}
\alias{plot.garma_diagnostics}
\alias{garma_plot_data}
\alias{garma_pit}
\title{Gráficos e dados de diagnóstico condicional}
\usage{
plot_diagnostics(object, ..., type = c("quantile", "cox-snell"), seed = NULL,
                 lag.max = 20L)
\method{plot}{garmaflex}(x, ...)
\method{plot}{garma_diagnostics}(x, which = c("series", "acf", "pacf",
    "histogram", "qq", "pit", "fitted", "acf-squared", "worm"), ...)
garma_plot_data(object, which = c("series", "acf", "pacf", "histogram",
    "qq", "pit", "fitted", "acf-squared", "worm", "half-normal"))
garma_pit(object, seed = NULL, plot = TRUE)
}
\arguments{
  \item{object, x}{Modelo ajustado por garma_fit ou, nas funções gráficas e
  extração, objeto já calculado por garma_diagnostics.}
  \item{which}{Painel a extrair ou vetor de painéis a exibir.
  Half-normal é restrito aos resíduos quantílicos.}
  \item{type}{Resíduos quantílicos ou Cox-Snell.}
  \item{seed}{Semente para PIT aleatorizado; restaura o estado aleatório.}
  \item{lag.max}{Máxima defasagem do correlograma.}
  \item{plot}{Se TRUE, desenha o histograma PIT.}
  \item{...}{Opções enviadas ao método gráfico. Em plot(fit), use which,
  type, seed e lag.max.}
}
\description{
Ferramentas para visualizar e extrair os diagnósticos, incluindo histograma
PIT uniforme, Q-Q normal ou exponencial, Q-Q detrendido (worm plot simples),
resíduos versus mu ajustado, série, ACF, PACF e ACF dos quadrados centrados.
}
\details{
O diagnóstico guarda um único sorteio de PIT quando há massas pontuais.
Reutilizando seu objeto os painéis ficam coerentes e nenhuma aleatorização
adicional ocorre. O PIT é retornado sem truncamento; apenas as
transformações dos resíduos são recortadas nos extremos. Ljung-Box e
limites ACF/PACF são referências aproximadas, não testes exatos para
todos os modelos GARMA. Para envelopes com reajuste, ver
\code{\link{garma_envelope}}. O argumento fitted representa mu, que nem
sempre é a média.
}
\value{\code{garma_plot_data} retorna um data frame ou objeto acf/histogram;
\code{garma_pit} retorna índices e probabilidades; as funções gráficas
retornam o diagnóstico invisivelmente.}
\examples{
set.seed(2)
d <- data.frame(y = rpois(100, 4))
m <- garma_fit(y ~ 1, d, family = "PO", trace = FALSE)
dg <- garma_diagnostics(m, seed = 5, plot = FALSE)
plot(dg, which = c("pit", "acf", "qq"))
head(garma_plot_data(dg, "series"))
head(garma_pit(m, seed = 5, plot = FALSE))
}
