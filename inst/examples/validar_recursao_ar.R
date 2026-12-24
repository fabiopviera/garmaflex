# Exemplo reprodutivel: compara as duas especificacoes AR da versao 0.3.5.
# Fonte de dados: simulacao sintetica, nao uma reproducao de artigo publicado.
library(garmaflex)

# Gera uma serie positiva com covariavel variavel no tempo.
# Gamma de gamlss.dist: mu e a media, sigma e o parametro de dispersao.
set.seed(321)
n <- 220L
dados <- data.frame(x = rnorm(n, sd = 0.6))
# Preditor sistematico conhecido (na escala log).
b <- 0.25 + 0.45 * dados$x
# A primeira observacao inicializa a trajetoria.
y <- numeric(n)
y[1L] <- gamlss.dist::rGA(1L, mu = exp(b[1L]), sigma = 0.35)
# Processo gerador AR direto com phi = 0.40, sem componente MA.
for (t in 2:n) {
  eta <- b[t] + 0.40 * log(y[t-1L])
  y[t] <- gamlss.dist::rGA(1L, mu = exp(eta), sigma = 0.35)
}
dados$y <- y

# Os ajustes usam a mesma amostra efetiva e a mesma familia distribucional.
m_centered <- garma_fit(y ~ x, dados, family = gamlss.dist::GA(),
  ar_lags = 1L, condition = 5, ar_type = "centered", trace = FALSE)
m_direct <- garma_fit(y ~ x, dados, family = gamlss.dist::GA(),
  ar_lags = 1L, condition = 5, ar_type = "direct", trace = FALSE)

# Criterios de informacao, estimativas e especificacao identificada em ingles.
print(AIC(m_centered, m_direct))
print(BIC(m_centered, m_direct))
summary(m_direct)

# Busca em grade: produto cartesiano de especificacoes e lags.
sel <- garma_select(y ~ x, dados, family = gamlss.dist::GA(),
  ar_grid = list(integer(), 1L, 1:2),
  ma_grid = list(integer(), 1L),
  ar_type = c("centered", "direct"), condition = 5, trace = FALSE)
print(sel)

# Previsao condicional as covariaveis futuras fornecidas.
futuro <- data.frame(x = c(0, 0.5, 1, 0.5, 0))
plugin <- predict(m_direct, newdata = futuro, method = "plugin")
sim <- predict(m_direct, newdata = futuro, method = "simulation",
               nsim = 200L, seed = 223)
print(plugin)
print(sim)

# Diagnosticos com o ar_type original.
diag <- garma_diagnostics(m_direct, type = "quantile", plot = FALSE)
print(diag)
# Aumente nsim para uma analise final; 9 serve apenas como demonstracao.
env <- garma_envelope(m_direct, nsim = 9L, seed = 703,
                      type = "half-normal", plot = FALSE)
# Os graficos podem ser obtidos separadamente.
# plot(diag, which = c("pit", "acf", "pacf", "qq"))
# plot(env)
