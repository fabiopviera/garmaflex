
# install.packages("garmaflex_0.2.1.tar.gz", repos = NULL, type = "source")

library(garmaflex)
library(ggplot2)
library(gamlss)
library(gamlss.dist)

set.seed(123)
n <- 400
phi <- 0.45

grafico_serie <- function(dados, titulo) {
  ggplot(dados, aes(x = tempo, y = y)) +
    geom_line() +
    labs(title = titulo, x = "Tempo", y = "Observação") +
    theme_minimal()
}

# 1. Reais: simulação t de Student e ajustes NO, PE e TF
y <- numeric(n)
y[1] <- rTF(1, mu = 0, sigma = 1, nu = 5)

for (t in 2:n) {
  mu <- phi * y[t - 1]
  y[t] <- rTF(1, mu = mu, sigma = 1, nu = 5)
}

dados_reais <- data.frame(tempo = seq_len(n), y = y)
print(grafico_serie(dados_reais, "Série t de Student"))

ajuste_no <- garma_fit(y ~ 1, dados_reais, family = NO(), ar_lags = 1, trace = FALSE)
ajuste_pe <- garma_fit(y ~ 1, dados_reais, family = PE(), ar_lags = 1, trace = FALSE)
ajuste_tf <- garma_fit(y ~ 1, dados_reais, family = TF(), ar_lags = 1, trace = FALSE)

print(AIC(ajuste_no, ajuste_pe, ajuste_tf))

# 2. Positivos: simulação gamma e ajustes WEI, GA e LOGNO2
y <- numeric(n)
y[1] <- rGA(1, mu = exp(1), sigma = 0.5)

for (t in 2:n) {
  mu <- exp(1 + phi * (log(y[t - 1]) - 1))
  y[t] <- rGA(1, mu = mu, sigma = 0.5)
}

dados_positivos <- data.frame(tempo = seq_len(n), y = y)
print(grafico_serie(dados_positivos, "Série gamma"))

ajuste_wei <- garma_fit(y ~ 1, dados_positivos, family = WEI(), ar_lags = 1, trace = FALSE)
ajuste_ga <- garma_fit(y ~ 1, dados_positivos, family = GA(), ar_lags = 1, trace = FALSE)
# LOGNO2 usa ligação log para a mediana condicional.
ajuste_logno <- garma_fit(y ~ 1, dados_positivos, family = LOGNO2(), ar_lags = 1, trace = FALSE)

print(AIC(ajuste_wei, ajuste_ga, ajuste_logno))

# 3. Intervalo (0, 1): simulação e ajuste beta
y <- numeric(n)
y[1] <- rBE(1, mu = 0.5, sigma = 0.3)

for (t in 2:n) {
  mu <- plogis(phi * qlogis(y[t - 1]))
  y[t] <- rBE(1, mu = mu, sigma = 0.3)
}

dados_unitarios <- data.frame(tempo = seq_len(n), y = y)
print(grafico_serie(dados_unitarios, "Série beta"))

ajuste_be <- garma_fit(y ~ 1, dados_unitarios, family = BE(), ar_lags = 1, trace = FALSE)
print(summary(ajuste_be))

# 4. Contagens: simulação e ajuste Poisson
zero <- 0.1
y <- integer(n)
y[1] <- rPO(1, mu = exp(0.8))

for (t in 2:n) {
  # Usa zero apenas dentro do log da contagem defasada.
  mu <- exp(0.8 + phi * (log(max(y[t - 1], zero)) - 0.8))
  y[t] <- rPO(1, mu = mu)
}

dados_contagens <- data.frame(tempo = seq_len(n), y = y)
print(grafico_serie(dados_contagens, "Série Poisson"))

ajuste_po <- garma_fit(y ~ 1, dados_contagens, family = PO(), ar_lags = 1,
                      zero = zero, trace = FALSE)
print(summary(ajuste_po))





plotar_ajustes <- function(dados, titulo, ...) {
  modelos <- list(...)
  
  ajustados <- lapply(modelos, function(modelo) {
    valores <- fitted(modelo)
    valores[-modelo$keep] <- NA_real_
    valores
  })
  
  curvas <- stack(ajustados)
  curvas$tempo <- rep(dados$tempo, times = length(modelos))
  
  ggplot(dados, aes(x = tempo, y = y)) +
    geom_line(colour = "grey65", linewidth = 0.5) +
    geom_line(
      data = curvas,
      aes(x = tempo, y = values, colour = ind),
      inherit.aes = FALSE,
      linewidth = 0.8,
      na.rm = TRUE
    ) +
    labs(title = titulo, x = "Tempo", y = "Valor", colour = "Ajuste") +
    theme_minimal() +
    theme(legend.position = "bottom")
}

# 1. Série nos reais
print(plotar_ajustes(
  dados_reais, "Série t de Student e ajustes",
  Normal = ajuste_no,
  `Exponencial potência` = ajuste_pe,
  `t de Student` = ajuste_tf
))

# 2. Série positiva
print(plotar_ajustes(
  dados_positivos, "Série gamma e ajustes",
  `Weibull (escala)` = ajuste_wei,
  `Gamma (média)` = ajuste_ga,
  `Lognormal (mediana)` = ajuste_logno
))

# 3. Série no intervalo (0, 1)
print(plotar_ajustes(
  dados_unitarios, "Série beta e ajuste",
  Beta = ajuste_be
))

# 4. Série de contagens
print(plotar_ajustes(
  dados_contagens, "Série Poisson e ajuste",
  Poisson = ajuste_po
))
