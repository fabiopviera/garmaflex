library(garmaflex)
set.seed(20261113)
n <- 420
d <- data.frame(x = rnorm(n), y = numeric(n))
base <- 1.2 + 0.2 * d$x
eta <- base
z <- numeric(n)
for (t in seq_len(n)) {
  if (t > 5) {
    eta[t] <- base[t] + 0.25 * (z[t - 5] - base[t - 5]) - 0.2 * (z[t - 2] - eta[t - 2])
  }
  d$y[t] <- rpois(1, exp(eta[t]))
  z[t] <- log(max(d$y[t], 0.1))
}
stopifnot(any(d$y == 0))

# Testa ma_init = "backcast" (compatibilidade exata com v0.2.1).
sparse <- garma_fit(y ~ x, d, family = gamlss.dist::PO,
                    ar_lags = 5, ma_lags = 2, ma_init = "backcast",
                    optimizer = "optim", trace = FALSE)
cf <- coef(sparse)
b <- unname(cf[1] + cf[2] * d$x)
manual <- b
for (t in 6:n) {
  manual[t] <- b[t] + cf["ar5"] * (z[t - 5] - b[t - 5]) + cf["ma2"] * (z[t - 2] - manual[t - 2])
}
stopifnot(
  sparse$convergence == 0L,
  all(is.finite(vcov(sparse))),
  all(is.na(fitted(sparse, "link")[1:5])),
  isTRUE(all.equal(manual[6:n], fitted(sparse, "link")[6:n], tolerance = 1e-12)),
  isTRUE(all.equal(sum(dpois(d$y[6:n], exp(manual[6:n]), log = TRUE)),
                   as.numeric(logLik(sparse)), tolerance = 1e-12))
)

# Testa previsao, simulacao e residuos (quantilico e Cox-Snell) com zeros.
future <- data.frame(x = c(0, 0.1))
draws <- simulate(sparse, nsim = 20, seed = 12, newdata = future)
fc <- predict(sparse, newdata = future, nsim = 20, seed = 12)
rq <- residuals(sparse, type = "quantile", seed = 99)
rcs <- residuals(sparse, type = "cox-snell", seed = 99)
stopifnot(
  identical(dim(draws), c(2L, 20L)),
  identical(fc$mean, rowMeans(draws)),
  all(is.na(rq[1:5])), all(is.finite(rq[6:n])),
  all(is.na(rcs[1:5])), all(is.finite(rcs[6:n]) & rcs[6:n] > 0),
  isTRUE(all.equal(rcs[6:n], -log1p(-pnorm(rq[6:n])), tolerance = 1e-10))
)

# A regressao volta a ser o padrao. Os nomes historicos devem produzir
# os mesmos coeficientes, inclusive ao prever de um objeto serializado.
for (scale in c("predictor", "response")) {
  ref <- garma_fit(y ~ 1, d, family = "PO", ma_lags = 2, ma_scale = scale,
                   trace = FALSE, hessian = FALSE)
  stopifnot(ref$ma_init == "regression")
  for (init in c("regression", "backcast", "baseline")) {
    other <- garma_fit(y ~ 1, d, family = "PO", ma_lags = 2, ma_scale = scale,
                       ma_init = init, trace = FALSE, hessian = FALSE)
    stopifnot(isTRUE(all.equal(coef(other), coef(ref), tolerance = 1e-12)))
    # Emula os nomes gravados antes da atualizacao e os estados sem *_raw.
    old <- other
    old$ma_init <- init
    old$state$eta_raw <- old$state$mu_raw <- NULL
    old <- unserialize(serialize(old, NULL))
    stopifnot(
      identical(simulate(old, h = 4, seed = 11), simulate(ref, h = 4, seed = 11)),
      identical(predict(old, h = 4, method = "plugin"),
                predict(ref, h = 4, method = "plugin"))
    )
  }
  # A opcao da 0.3.0 continua zerando as inovacoes condicionadas.
  zero <- garma_fit(y ~ 1, d, family = "PO", ma_lags = 2, ma_scale = scale,
                    ma_init = "zero_error", trace = FALSE, hessian = FALSE)
  stopifnot(isTRUE(all.equal(zero$state$eta[3], zero$state$b[3], tolerance = 1e-12)))
  initial <- if (scale == "predictor") {
    ref$z[1] - ref$state$b[1]
  } else {
    d$y[1] - exp(ref$state$b[1])
  }
  expected <- unname(ref$state$b[3] + ref$ma * initial)
  stopifnot(isTRUE(all.equal(ref$state$eta[3], expected, tolerance = 1e-12)))
}

# Com condicionamento longo, o historico de previsao inclui instantes
# anteriores ao primeiro ajuste. Reconstitui esses estados se nao houver
# eta_raw ou mu_raw no objeto salvo, sem perder erros ja observados.
set.seed(91)
short <- data.frame(y = rnorm(25))
for (scale in c("predictor", "response")) {
  for (init in c("regression", "zero_error")) {
    fit <- garma_fit(y ~ 1, short, ma_lags = 13, ma_scale = scale, condition = 16,
                     ma_init = init, trace = FALSE, hessian = FALSE)
    old <- fit
    old$state$eta_raw <- old$state$mu_raw <- NULL
    stopifnot(identical(simulate(fit, h = 6, seed = 1), simulate(old, h = 6, seed = 1)))
  }
}
