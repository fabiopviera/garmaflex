library(garmaflex)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

set.seed(11)
n <- 160L
d <- data.frame(x = rnorm(n))
b <- 2 + 0.3 * d$x
d$y <- NA_real_
d$y[1] <- exp(b[1])
for (i in 2:n) {
  mu <- exp(b[i] + 0.5 * (log(d$y[i - 1]) - b[i - 1]))
  d$y[i] <- gamlss.dist::rGA(1, mu = mu, sigma = 0.2)
}
train <- d[1:140, ]
test <- d[141:160, ]

# O estado recalculado com as proprias estimativas reproduz o do ajuste, em
# todas as inicializacoes e nas duas escalas MA.
for (scale in c("predictor", "response")) {
  for (init in c("regression", "zero_error", "garmafit")) {
    f <- garma_fit(y ~ x, train, family = gamlss.dist::GA, ar_lags = 1,
                   ma_lags = 1, ma_scale = scale, ma_init = init,
                   hessian = FALSE, trace = FALSE)
    r <- garmaflex:::refilter(f)
    for (nm in c("b", "eta", "mu", "eta_raw", "mu_raw", "extra")) {
      stopifnot(isTRUE(all.equal(r$state[[nm]], f$state[[nm]])))
    }
  }
}

fit <- garma_fit(y ~ x, train, family = gamlss.dist::GA, ar_lags = 1,
                 ma_lags = 1, trace = FALSE)
stopifnot(fit$convergence == 0L, all(is.finite(vcov(fit))))

# Atualizar equivale a filtrar a serie inteira com os mesmos parametros.
up <- garma_update(fit, test)
z <- log(d$y)
base <- drop(cbind(1, d$x) %*% fit$beta)
eta <- base
for (t in 2:n) {
  eta[t] <- base[t] + fit$ar * (z[t - 1] - base[t - 1]) +
    fit$ma * (z[t - 1] - eta[t - 1])
}
stopifnot(isTRUE(all.equal(unname(fitted(up, "link")[2:n]), eta[2:n])),
          identical(coef(up), coef(fit)),
          length(residuals(up)) == n,
          fails(garma_update(fit, data.frame(x = 1))),
          fails(garma_update(fit, data.frame(x = 1, y = -1))))

# O padrao e a chamada explicita coincidem.
p0 <- predict(fit, test, nsim = 200, seed = 5)
stopifnot(identical(p0, predict(fit, test, nsim = 200, seed = 5,
                                uncertainty = "none", innovation = "model")))

# Covariancia nula: parametros sorteados iguais as estimativas.
zero <- fit
zero$covariance[] <- 0
s <- garmaflex:::parameter_sampler(zero)(1L, 1L)
stopifnot(isTRUE(all.equal(coef(s), coef(fit))))

# Os sorteios seguem a normal com a covariancia do ajuste.
set.seed(8)
draw <- garmaflex:::parameter_sampler(fit)
par <- t(sapply(1:1500, function(i) {
  m <- draw(i, 1L)
  if (is.null(m)) rep(NA_real_, length(coef(fit))) else coef(m)
}))
par <- par[stats::complete.cases(par), ]
sd_ratio <- apply(par, 2, sd) / sqrt(diag(vcov(fit)))
stopifnot(nrow(par) > 1300, all(abs(sd_ratio - 1) < 0.15))

# Bootstrap: cada modelo usa a reestimativa menos duas vezes o vies medio.
set.seed(21)
raw <- t(sapply(1:6, function(i) garmaflex:::bootstrap_parameters(fit)))
set.seed(21)
pick <- garmaflex:::bootstrap_sampler(fit, 6L)
got <- t(sapply(1:6, function(i) coef(pick(i, 1L))))
bias <- colMeans(raw) - coef(fit)
stopifnot(isTRUE(all.equal(unname(got), unname(sweep(raw, 2, 2 * bias)))),
          isTRUE(all.equal(colMeans(got), coef(fit) - bias)))

# Correcao que levaria a um modelo instavel: e reduzida, sem perder a replica.
near_one <- rbind(coef(fit), coef(fit))
near_one[, "ar1"] <- c(-0.9, -0.8)
fixed <- garmaflex:::correct_bias(fit, near_one)
stopifnot(all(vapply(fixed, function(m) abs(m$ar) < 1, logical(1))))

# Todas as opcoes produzem limites validos e sao reprodutiveis.
state <- .Random.seed
for (u in c("none", "parameters", "bootstrap")) {
  for (inn in c("model", "residual")) {
    a <- predict(fit, test, nsim = 100, seed = 3, uncertainty = u,
                 innovation = inn, nboot = 5)
    b2 <- predict(fit, test, nsim = 100, seed = 3, uncertainty = u,
                  innovation = inn, nboot = 5)
    stopifnot(identical(a, b2), nrow(a) == 20L, all(is.finite(a$lower)),
              all(a$lower > 0), all(a$lower <= a$upper))
  }
}
stopifnot(identical(.Random.seed, state))

# Com choques reamostrados e um passo a frente, os valores possiveis sao
# exatamente q(residuo PIT).
one <- simulate(fit, nsim = 300, seed = 4, newdata = test[1, ],
                innovation = "residual")
mu1 <- predict(fit, test[1, ], method = "plugin")$mu
pit <- residuals(fit, type = "pit")[fit$keep]
support <- gamlss.dist::qGA(pit, mu = mu1, sigma = fit$state$extra$sigma)
near <- vapply(as.numeric(one), function(v) min(abs(v - support) / v), numeric(1))
stopifnot(all(near < 1e-8))

# Quantil discreto por busca, contra qpois().
u <- c(1e-6, 0.1, 0.5, 0.9, 0.99999)
for (m in c(0.3, 7, 400)) {
  stopifnot(identical(garmaflex:::discrete_quantile(ppois, u, lambda = m),
                      as.numeric(qpois(u, m))))
}
k <- data.frame(y = rpois(120, 5))
dls <- garma_fit(y ~ 1, k, family = DLS("normal"), ar_lags = 1,
                 hessian = FALSE, trace = FALSE)
pk <- predict(dls, h = 3, nsim = 100, seed = 1, innovation = "residual")
stopifnot(all(pk$lower == floor(pk$lower)), all(pk$lower >= 0))

# Suporte unitario e splines.
k$u <- rKUM_Q(120, mu = 0.6, phi = 3)
unit <- garma_fit(u ~ 1, k, family = KUM_Q(), ar_lags = 1, trace = FALSE)
pu <- predict(unit, h = 3, nsim = 100, seed = 1, uncertainty = "parameters",
              innovation = "residual")
stopifnot(all(pu$lower > 0), all(pu$upper < 1))
smooth <- garma_fit(y ~ s(x, k = 5), train, ar_lags = 1, trace = FALSE)
r <- garmaflex:::refilter(smooth)
stopifnot(isTRUE(all.equal(r$state$eta, smooth$state$eta)))
ps <- predict(garma_update(smooth, test[1:5, ]), test[6:8, ], nsim = 100,
              seed = 1)
stopifnot(all(is.finite(ps$mean)))

# Argumentos incompativeis.
nohess <- garma_fit(y ~ x, train, family = gamlss.dist::GA, ar_lags = 1,
                    hessian = FALSE, trace = FALSE)
stopifnot(
  fails(predict(nohess, test, uncertainty = "parameters")),
  fails(predict(fit, test, method = "plugin", uncertainty = "parameters")),
  fails(predict(fit, test, uncertainty = "bootstrap", nboot = 1)),
  fails(predict(up, test, uncertainty = "bootstrap"))
)

# Origem movel sem reajuste.
cv <- garma_cv(y ~ x, d, family = gamlss.dist::GA, ar_lags = 1, ma_lags = 1,
               initial = 140, h = 2, step = 6, nsim = 100, seed = 1,
               refit = FALSE)
second <- garma_update(fit, d[141:146, ])
plug <- predict(second, d[147:148, ], method = "plugin")
f2 <- cv$forecasts[cv$forecasts$origin == 146, ]
stopifnot(identical(as.numeric(cv$origins), c(140, 146, 152, 158)),
          nrow(cv$failures) == 0L, all(abs(f2$median / plug$mu - 1) < 0.2),
          fails(garma_cv(y ~ x, d, family = gamlss.dist::GA, initial = 140,
                         window = "sliding", refit = FALSE)))
print(cv)
cvp <- garma_cv(y ~ x, d, family = gamlss.dist::GA, ar_lags = 1, initial = 150,
                h = 2, step = 5, nsim = 100, seed = 1,
                uncertainty = "parameters")
stopifnot(nrow(cvp$failures) == 0L)
acc <- garma_accuracy(fit, test, nsim = 100, seed = 1, innovation = "residual")
stopifnot(is.finite(acc$overall$CRPS))

# Grafico devolve a mesma previsao, inclusive com um passo.
grDevices::pdf(NULL)
g <- plot_forecast(fit, test, nsim = 200, seed = 5, observed = test$y)
plot_forecast(fit, test[1, ], nsim = 50, seed = 5)
invisible(grDevices::dev.off())
stopifnot(identical(g, p0))
