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

# Transformacao restrita: so e exigida quando uma defasagem futura a usa.
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
restrita <- function(y) {
  if (any(y != floor(y))) stop("apenas contagens inteiras")
  log(pmax(y, 0.1))
}
set.seed(2)
k <- data.frame(y = rpois(150, 5))
ajusta <- function(...) {
  suppressWarnings(garma_fit(y ~ 1, k, family = gamlss.dist::PO, ...,
                             hessian = FALSE, trace = FALSE))
}

# Modelo estatico: a transformacao nao participa, mesmo se nunca for valida.
sempre_falha <- function(y) stop("fora do dominio")
for (g in list(restrita, sempre_falha)) {
  estatico <- ajusta(lag_transform = g)
  p <- predict(estatico, h = 3, method = "plugin")
  b <- unname(coef(estatico)[1])
  stopifnot(isTRUE(all.equal(p$eta, rep(b, 3))),
            isTRUE(all.equal(p$mu, rep(exp(b), 3))),
            nrow(predict(estatico, h = 3, nsim = 50, seed = 1)) == 3L)
}

# So MA: as inovacoes futuras sao zero, entao g(mu) nao e necessaria.
ma <- ajusta(ma_lags = 1, lag_transform = restrita)
p <- predict(ma, h = 3, method = "plugin")
b <- unname(coef(ma)["beta:(Intercept)"])
e <- log(max(k$y[150], 0.1)) - fitted(ma, "link")[150]
stopifnot(isTRUE(all.equal(p$eta, c(b + unname(coef(ma)["ma1"]) * e, b, b))))

# AR(1): um passo so usa o passado; o segundo precisa de g(mu) e deve falhar.
ar <- ajusta(ar_lags = 1, lag_transform = restrita)
stopifnot(is.finite(predict(ar, h = 1, method = "plugin")$mu),
          fails(predict(ar, h = 2, method = "plugin")),
          nrow(predict(ar, h = 2, nsim = 50, seed = 1)) == 2L)
