library(garmaflex)

# Regressao: o plug-in deve usar lag_transform(mu) nas defasagens AR futuras
# e zerar as inovacoes MA futuras. As identidades valem para quaisquer
# coeficientes, com ou sem convergencia do otimizador.
set.seed(1)
d <- data.frame(y = as.numeric(arima.sim(list(ar = 0.6), 200)) + 20)
f <- function(y) y - 10

for (tipo in c("centered", "direct")) {
  fit <- suppressWarnings(garma_fit(
    y ~ 1, d, ar_lags = 1, ma_lags = 1, ar_type = tipo,
    lag_transform = f, hessian = FALSE, trace = FALSE
  ))
  p <- predict(fit, h = 3, method = "plugin")
  b <- unname(coef(fit)["beta:(Intercept)"])
  phi <- unname(coef(fit)["ar1"])
  kappa <- if (tipo == "centered") 1 else 0
  esperado <- b + phi * (f(p$mu[1:2]) - kappa * b)
  stopifnot(isTRUE(all.equal(p$eta[2:3], esperado)))
}
