library(garmaflex)

set.seed(3)
d <- data.frame(y = as.numeric(arima.sim(list(ar = 0.5), 130)) + 10)
train <- d[1:120, , drop = FALSE]
test <- d[121:130, , drop = FALSE]
fit <- garma_fit(y ~ 1, train, ar_lags = 1, hessian = FALSE, trace = FALSE)

acc <- garma_accuracy(fit, test, nsim = 500, seed = 10)
f <- acc$forecasts

# Mesmas trajetorias e intervalos de predict().
p <- predict(fit, h = 10, nsim = 500, seed = 10, point = "median")
stopifnot(isTRUE(all.equal(f$median, p$median)),
          isTRUE(all.equal(f$lower, p$lower)),
          isTRUE(all.equal(f$upper, p$upper)))

# CRPS e demais metricas conferidos por calculo direto.
x <- simulate(fit, nsim = 500, seed = 10, h = 10)
crps <- sapply(1:10, function(i) {
  mean(abs(x[i, ] - test$y[i])) - mean(abs(outer(x[i, ], x[i, ], "-"))) / 2
})
stopifnot(isTRUE(all.equal(f$crps, crps)),
          isTRUE(all.equal(acc$overall$CRPS, mean(crps))),
          isTRUE(all.equal(acc$overall$MAE, mean(abs(test$y - f$median)))),
          isTRUE(all.equal(acc$overall$RMSE, sqrt(mean((test$y - rowMeans(x))^2)))),
          isTRUE(all.equal(acc$overall$coverage,
                           mean(test$y >= f$lower & test$y <= f$upper))))

# Uma so previsao pontual para MAE e RMSE, quando pedida.
for (tipo in c("median", "mean")) {
  o <- garma_accuracy(fit, test, nsim = 500, seed = 10, point = tipo)
  centro <- o$forecasts[[tipo]]
  stopifnot(isTRUE(all.equal(o$overall$MAE, mean(abs(test$y - centro)))),
            isTRUE(all.equal(o$overall$RMSE, sqrt(mean((test$y - centro)^2)))),
            identical(o$overall$CRPS, acc$overall$CRPS))
}
cvm <- garma_cv(y ~ 1, d, ar_lags = 1, initial = 100, h = 3, step = 5,
                nsim = 500, seed = 10, point = "median")
stopifnot(isTRUE(all.equal(cvm$overall$RMSE,
  sqrt(mean((cvm$forecasts$observed - cvm$forecasts$median)^2)))))

# A resposta observada nao pode interferir na previsao.
changed <- test
changed$y <- changed$y + 100
g <- garma_accuracy(fit, changed, nsim = 500, seed = 10)$forecasts
stopifnot(identical(f$median, g$median), identical(f$lower, g$lower),
          identical(f$upper, g$upper))
stopifnot(inherits(try(garma_accuracy(fit, data.frame(a = 1:3)), silent = TRUE),
                   "try-error"))

# Origem movel: origens 100, 105, ..., 125.
set.seed(99)
state <- .Random.seed
cv <- garma_cv(y ~ 1, d, ar_lags = 1, initial = 100, h = 3, step = 5,
               nsim = 500, seed = 10)
stopifnot(identical(.Random.seed, state),
          identical(as.numeric(cv$origins), seq(100, 125, by = 5)),
          nrow(cv$forecasts) == 18L, nrow(cv$by_horizon) == 3L,
          all(cv$by_horizon$n == 6L), nrow(cv$failures) == 0L)
first <- garma_fit(y ~ 1, d[1:100, , drop = FALSE], ar_lags = 1,
                   hessian = FALSE, trace = FALSE)
a1 <- garma_accuracy(first, d[101:103, , drop = FALSE], nsim = 500, seed = 10)
stopifnot(isTRUE(all.equal(cv$forecasts$crps[1:3], a1$forecasts$crps)))
sliding <- garma_cv(y ~ 1, d, ar_lags = 1, initial = 100, h = 3, step = 5,
                    window = "sliding", nsim = 500, seed = 10)
stopifnot(nrow(sliding$forecasts) == 18L)
print(acc)
print(cv)

# Covariavel com spline: as bases sao reconstruidas em cada origem.
set.seed(4)
d$x <- runif(130)
d$w <- sin(2 * pi * d$x) + as.numeric(arima.sim(list(ar = 0.4), 130, sd = 0.3))
smooth <- garma_cv(w ~ s(x, k = 5, bs = "cr"), d, ar_lags = 1, initial = 100,
                   h = 2, step = 10, nsim = 300, seed = 1)
stopifnot(nrow(smooth$forecasts) == 6L, all(is.finite(smooth$forecasts$crps)))

# Familia discreta: intervalos em valores inteiros.
d$k <- rpois(130, 5)
count <- garma_cv(k ~ 1, d, family = gamlss.dist::PO, ar_lags = 1,
                  initial = 120, h = 5, step = 5, nsim = 500, seed = 2)
stopifnot(all(count$forecasts$lower == floor(count$forecasts$lower)),
          all(count$forecasts$upper == floor(count$forecasts$upper)))
