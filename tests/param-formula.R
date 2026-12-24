library(garmaflex)
ns <- asNamespace("garmaflex")
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
near <- function(a, b, tolerance = 1e-6) {
  isTRUE(all.equal(unname(a), unname(b), tolerance = tolerance))
}
quick <- function(...) {
  suppressWarnings(garma_fit(..., hessian = FALSE, trace = FALSE))
}

# Dados Gama AR(1) com log(sigma) = -1.5 + 0.5 x.
set.seed(80)
n <- 600L
d <- data.frame(x = rnorm(n), g = factor(rep(c("a", "b", "c"), length.out = n)))
s_true <- exp(-1.5 + 0.5 * d$x)
b <- 1 + 0.2 * d$x
d$y <- NA_real_
d$y[1] <- exp(b[1])
for (i in 2:n) {
  mu <- exp(b[i] + 0.5 * (log(d$y[i - 1]) - b[i - 1]))
  d$y[i] <- gamlss.dist::rGA(1, mu = mu, sigma = s_true[i])
}
train <- d[1:590, ]
test <- d[591:600, ]
fit <- garma_fit(y ~ x, train, family = gamlss.dist::GA, ar_lags = 1,
                 param_formula = list(sigma = ~ x), trace = FALSE)
cf <- coef(fit)
stopifnot(identical(names(cf), c("beta:(Intercept)", "beta:x", "ar1",
                                 "sigma:(Intercept)", "sigma:x")),
          fit$convergence == 0L, all(is.finite(vcov(fit))),
          abs(cf["sigma:x"] - 0.5) < 0.12, abs(cf["sigma:(Intercept)"] + 1.5) < 0.12)

# Valores ajustados, residuos e verossimilhanca por calculo direto.
sigma <- exp(cf["sigma:(Intercept)"] + cf["sigma:x"] * train$x)
k <- fit$keep
stopifnot(near(fitted(fit, "sigma")[k], sigma[k]), is.na(fitted(fit, "sigma")[1]),
          near(residuals(fit)[k],
               qnorm(gamlss.dist::pGA(train$y[k], mu = fitted(fit)[k], sigma = sigma[k]))),
          near(as.numeric(logLik(fit)),
               sum(gamlss.dist::dGA(train$y[k], mu = fitted(fit)[k], sigma = sigma[k],
                                    log = TRUE))),
          near(fitted(fit, "median")[k],
               gamlss.dist::qGA(0.5, mu = fitted(fit)[k], sigma = sigma[k])),
          attr(logLik(fit), "df") == 5)

# Maximo de um modelo normal estatico contra optim() com dnorm().
small <- train[1:120, ]
static <- quick(log(y) ~ x, small, param_formula = list(sigma = ~ x + g))
W <- model.matrix(~ x + g, small)
direct <- optim(c(1, 0, -1, 0, 0, 0), function(p) {
  -sum(dnorm(log(small$y), p[1] + p[2] * small$x, exp(drop(W %*% p[3:6])), log = TRUE))
}, method = "BFGS", control = list(reltol = 1e-12, maxit = 1000))
stopifnot(abs(as.numeric(logLik(static)) + direct$value) < 1e-5)

# Sem regressores, tudo como antes.
plain <- quick(y ~ x, small, family = gamlss.dist::GA, ar_lags = 1)
for (f in list(list(), list(sigma = ~ 1))) {
  same <- quick(y ~ x, small, family = gamlss.dist::GA, ar_lags = 1, param_formula = f)
  stopifnot(identical(coef(same), coef(plain)))
}
stopifnot("link:sigma" %in% names(coef(plain)))

# Gradiente contra diferencas centrais, em varias familias e parametros.
small$u <- rKUM_Q(120, mu = 0.6, phi = 3)
small$k <- rpois(120, 5)
fits <- list(
  quick(y ~ x, small, family = gamlss.dist::GA, ar_lags = 1, ma_lags = 2,
        param_formula = list(sigma = ~ x + g)),
  quick(y ~ x, small, family = gamlss.dist::GA, ar_lags = 1, ma_lags = 1,
        ma_scale = "response", ar_type = "direct", param_formula = list(sigma = ~ x)),
  quick(log(y) ~ x, small, family = gamlss.dist::TF, ar_lags = 1,
        param_formula = list(sigma = ~ x)),
  quick(u ~ 1, small, family = KUM_Q(), ar_lags = 1, param_formula = list(phi = ~ x)),
  quick(k ~ 1, small, family = DLS("normal"), ar_lags = 1,
        param_formula = list(sigma = ~ x))
)
for (f in fits) {
  target <- ns$conditional_objective(f)
  par <- coef(f) + rep_len(c(0.02, -0.01, 0.015), length(coef(f)))
  numeric_value <- vapply(seq_along(par), function(j) {
    h <- replace(numeric(length(par)), j, 1e-5)
    (target$value(par + h) - target$value(par - h)) / 2e-5
  }, numeric(1))
  stopifnot(near(target$value(coef(f)), -as.numeric(logLik(f))),
            max(abs(target$gradient(par) - numeric_value) /
                  pmax(1, abs(numeric_value))) < 1e-4)
}
two <- quick(log(y) ~ 1, train, family = gamlss.dist::TF,
             param_formula = list(nu = ~ x, sigma = ~ x))
stopifnot(identical(names(coef(two))[2:5],
                    c("sigma:(Intercept)", "sigma:x", "nu:(Intercept)", "nu:x")))

# Previsao: a dispersao futura segue as covariaveis futuras.
sigma_future <- exp(cf["sigma:(Intercept)"] + cf["sigma:x"] * test$x)
acc <- garma_accuracy(fit, test, nsim = 200, seed = 1)$forecasts
mu1 <- predict(fit, test[1, ], method = "plugin")$mu
stopifnot(near(acc$logs[1], -gamlss.dist::dGA(test$y[1], mu = mu1,
                                             sigma = sigma_future[1], log = TRUE)))
flat <- quick(log(y) ~ 1, train, param_formula = list(sigma = ~ x))
draws <- simulate(flat, nsim = 4000, seed = 1, newdata = data.frame(x = c(-2, 2)))
expected <- exp(coef(flat)["sigma:(Intercept)"] + coef(flat)["sigma:x"] * c(-2, 2))
stopifnot(max(abs(apply(draws, 1, sd) / expected - 1)) < 0.06)

# O plug-in dispensa os regressores de sigma; a simulacao os exige.
only_mu <- data.frame(z = 1:3)
stopifnot(nrow(predict(flat, only_mu, method = "plugin")) == 3L,
          nrow(predict(flat, h = 3, method = "plugin")) == 3L,
          fails(predict(flat, only_mu)), fails(predict(flat, h = 3)))

# Incerteza, atualizacao, origem movel, selecao e diagnosticos.
for (u in c("parameters", "bootstrap")) {
  for (inn in c("model", "residual")) {
    p <- predict(fit, test, nsim = 40, seed = 1, uncertainty = u, innovation = inn,
                 nboot = 4)
    stopifnot(all(is.finite(p$upper)), all(p$lower > 0))
  }
}
up <- garma_update(fit, test)
whole <- ns$refilter(quick(y ~ x, d, family = gamlss.dist::GA, ar_lags = 1,
                           param_formula = list(sigma = ~ x)), cf)
stopifnot(near(fitted(up)[k], fitted(whole)[k]),
          near(fitted(up, "sigma")[591:600], sigma_future),
          near(fitted(up)[591:600], fitted(whole)[591:600]))
cv <- garma_cv(y ~ x, d[1:130, ], family = gamlss.dist::GA, ar_lags = 1,
               param_formula = list(sigma = ~ x), initial = 120, h = 2, step = 4,
               nsim = 50, seed = 1)
sel <- suppressWarnings(garma_select(
  y ~ x, small, family = gamlss.dist::GA, ar_grid = list(integer(), 1L),
  ma_grid = list(integer()), param_formula = list(sigma = ~ x)))
stopifnot(nrow(cv$failures) == 0L, "sigma:x" %in% names(coef(sel$best)))
env <- garma_envelope(garma_fit(y ~ x, small, family = gamlss.dist::GA, ar_lags = 1,
                                param_formula = list(sigma = ~ x), trace = FALSE),
                      nsim = 3, seed = 1, plot = FALSE)
cent <- garma_centiles(fit, cent = c(10, 90), plot = FALSE)
stopifnot(inherits(env, "garma_envelope"),
          near(cent$centiles[, 2], gamlss.dist::qGA(0.9, mu = fitted(fit)[k],
                                                    sigma = sigma[k])))
ci <- confint(fit, "sigma:x", method = "profile")
stopifnot(ci[1] < cf["sigma:x"], ci[2] > cf["sigma:x"],
          max(abs(ci - confint(fit, "sigma:x"))) < 0.02)
smooth <- quick(log(y) ~ s(x, k = 5), small, ar_lags = 1,
                param_formula = list(sigma = ~ x))
stopifnot(smooth$convergence == 0L,
          nrow(predict(smooth, test[1:2, ], nsim = 20, seed = 1)) == 2L)
stopifnot(any(grepl("sigma ~ *x", capture.output(print(summary(fit))))),
          any(grepl("sigma ~ *x", capture.output(print(fit)))))

# Entradas invalidas.
bad <- list(~ x, list(~ x), list(mu = ~ x), list(nada = ~ x), list(sigma = y ~ x),
            list(sigma = ~ s(x)), list(sigma = ~ offset(x)), list(sigma = ~ .),
            list(sigma = ~ x + I(2 * x)))
for (f in bad) {
  stopifnot(fails(garma_fit(y ~ x, small, family = gamlss.dist::GA,
                            param_formula = f, trace = FALSE)))
}
