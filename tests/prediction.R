library(garmaflex)

# Confronta o plug-in com uma recursao escrita sem walk_garma().
# Um offset futuro variavel e lags esparsos detectam trocas entre b e eta.
set.seed(312)
n <- 180L
train <- data.frame(x = rnorm(n), off = rnorm(n, sd = 0.1))
train$y <- rpois(n, exp(1.2 + 0.2 * train$x + train$off))
future <- data.frame(x = seq(-1, 1, length.out = 10), off = (1:10) / 30)
for (scale in c("predictor", "response")) {
  fit <- garma_fit(y ~ x + offset(off), train, family = "PO",
                   ar_lags = c(1, 4), ma_lags = c(2, 3), ma_scale = scale,
                   hessian = FALSE, trace = FALSE)
  stopifnot(fit$convergence == 0L)
  b <- c(fit$state$b, drop(model.matrix(~ x, future) %*% fit$beta) + future$off)
  z <- c(log(pmax(train$y, 0.1)), numeric(10))
  # A inovacao MA e observada ate n e vale zero a partir de n + 1.
  e <- if (scale == "predictor") {
    z[seq_len(n)] - fitted(fit, "link")
  } else {
    train$y - fitted(fit)
  }
  e <- c(e, numeric(10))
  for (t in n + 1:10) {
    z[t] <- b[t] + fit$ar[1] * (z[t-1] - b[t-1]) +
      fit$ar[2] * (z[t-4] - b[t-4]) + fit$ma[1] * e[t-2] + fit$ma[2] * e[t-3]
  }

  # Nem o gerador da familia nem o estado global do RNG podem ser usados.
  fit$family$r <- function(...) stop("O plug-in tentou simular.")
  rng <- .Random.seed
  plug <- predict(fit, newdata = future, method = "plugin")
  stopifnot(
    identical(.Random.seed, rng),
    identical(plug$h, 1:10),
    isTRUE(all.equal(plug$eta, tail(z, 10), tolerance = 1e-12)),
    isTRUE(all.equal(plug$mu, exp(tail(z, 10)), tolerance = 1e-12)),
    identical(plug, predict(fit, future, seed = 7, nsim = 3, method = "plugin")),
    inherits(try(predict(fit, future, method = "desconhecido"), silent = TRUE), "try-error"),
    inherits(try(predict(fit, future, h = 2, method = "plugin"), silent = TRUE), "try-error")
  )
}

# Sem AR nem MA, o plug-in e a inversa do link da regressao, mesmo
# com tau diferente de 0.5. A mediana simulada tem outra interpretacao.
set.seed(825)
fam <- KUM_Q(tau = 0.25)
y <- fam$garma_distribution$r(150, mu = 0.55, phi = 3)
fit <- garma_fit(y ~ 1, data.frame(y), family = fam, hessian = FALSE, trace = FALSE)
fc <- predict(fit, h = 3, method = "plugin")
stopifnot(isTRUE(all.equal(fc$mu, rep(unname(plogis(fit$beta)), 3))))
