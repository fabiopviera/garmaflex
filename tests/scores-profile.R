library(garmaflex)
ns <- asNamespace("garmaflex")
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
close_to <- function(a, b, tolerance = 1e-6) {
  isTRUE(all.equal(unname(a), unname(b), tolerance = tolerance))
}

# Escore do intervalo em casos feitos a mao, com alpha = 0.2.
stopifnot(close_to(ns$interval_score(1, 3, c(2, 0.5, 4), 0.8), c(2, 7, 12)))
# Media de densidades, sem perda de precisao em valores muito negativos.
l <- rbind(log(c(0.2, 0.4)), c(-1000, -1000), c(-Inf, -Inf))
stopifnot(close_to(ns$log_score(l), c(-log(0.3), 1000, Inf)))

set.seed(31)
d <- data.frame(y = as.numeric(arima.sim(list(ar = 0.6), 152)) + 10)
train <- d[1:150, , drop = FALSE]
test <- d[151:152, , drop = FALSE]
fit <- garma_fit(y ~ 1, train, ar_lags = 1, trace = FALSE)
acc <- garma_accuracy(fit, test, nsim = 4000, seed = 1)
f <- acc$forecasts

# Normal AR(1): preditiva exata N(mu_h, sigma^2) e N(mu_h, sigma^2 (1 + phi^2)).
mu <- predict(fit, h = 2, method = "plugin")$mu
sigma <- fit$state$extra$sigma
exact <- -dnorm(test$y, mu, sigma * sqrt(c(1, 1 + fit$ar^2)), log = TRUE)
stopifnot(close_to(f$logs[1], exact[1]), abs(f$logs[2] - exact[2]) < 0.03,
          close_to(f$interval_score,
                   ns$interval_score(f$lower, f$upper, test$y, 0.95)),
          close_to(acc$overall$LogS, mean(f$logs)),
          close_to(acc$overall$IS, mean(f$interval_score)))

# As trajetorias sao as mesmas de simulate().
stopifnot(close_to(f$mean, rowMeans(simulate(fit, nsim = 4000, seed = 1, h = 2))))

# Residuos reamostrados: sem densidade. Fora do suporte: escore infinito.
r <- garma_accuracy(fit, test, nsim = 50, seed = 1, innovation = "residual")
stopifnot(all(is.na(r$forecasts$logs)), all(is.finite(r$forecasts$interval_score)))
set.seed(32)
k <- data.frame(y = rpois(80, 4))
po <- garma_fit(y ~ 1, k, family = gamlss.dist::PO, trace = FALSE)
s <- garma_accuracy(po, data.frame(y = c(3, 2.5)), nsim = 50, seed = 1)$forecasts
stopifnot(close_to(s$logs[1], -dpois(3, exp(coef(po)[1]), log = TRUE)),
          s$logs[2] == Inf)
for (u in c("parameters", "bootstrap")) {
  a <- garma_accuracy(fit, test, nsim = 50, seed = 1, uncertainty = u, nboot = 5)
  stopifnot(all(is.finite(a$forecasts$logs)))
}
print(acc)

# Wald: igual ao metodo padrao do R.
stopifnot(identical(confint(fit), stats::confint.default(fit)),
          identical(confint(fit, 2, 0.9), stats::confint.default(fit, "ar1", 0.9)))

# Perfil na normal i.i.d., com solucao fechada para a media e o log do desvio.
set.seed(33)
x <- rnorm(40, 5, 2)
iid <- garma_fit(y ~ 1, data.frame(y = x), trace = FALSE)
ci <- confint(iid, method = "profile")
n <- length(x)
s0 <- sqrt(mean((x - mean(x))^2))
half <- s0 * sqrt(exp(qchisq(0.95, 1) / n) - 1)
drop_log_sigma <- function(v) {
  n * (v - log(s0)) + n / 2 * (s0^2 * exp(-2 * v) - 1) - qchisq(0.95, 1) / 2
}
ends <- c(uniroot(drop_log_sigma, c(log(s0) - 1, log(s0)), tol = 1e-9)$root,
          uniroot(drop_log_sigma, c(log(s0), log(s0) + 1), tol = 1e-9)$root)
stopifnot(identical(dimnames(ci), dimnames(confint(iid))),
          max(abs(ci[1, ] - (mean(x) + c(-1, 1) * half))) < 1e-3,
          max(abs(ci[2, ] - ends)) < 1e-3)

# Com AR: a queda no limite e a esperada, e a estimativa fica dentro.
p <- confint(fit, "ar1", method = "profile")
target <- ns$conditional_objective(fit)
at_limit <- vapply(p[1, ], function(v) {
  stats::optimize(function(b) {
    stats::optimize(function(ls) target$value(c(b, v, ls)), c(-2, 2),
                    tol = 1e-8)$objective
  }, c(5, 15), tol = 1e-8)$objective
}, numeric(1))
stopifnot(close_to(target$value(coef(fit)), -as.numeric(logLik(fit))),
          max(abs(at_limit - target$value(coef(fit)) - qchisq(0.95, 1) / 2)) < 0.01,
          p[1, 1] < fit$ar, p[1, 2] > fit$ar)

# Media restrita a valores positivos: o limite inferior e a fronteira, nao um
# cruzamento do corte. O superior e regular, com solucao fechada.
positive_mean <- garma_family(
  name = "NOpos", type = "Continuous",
  d = function(x, mu, sigma, log = FALSE) stats::dnorm(x, mu, sigma, log = log),
  p = function(q, mu, sigma) stats::pnorm(q, mu, sigma),
  r = function(n, mu, sigma) stats::rnorm(n, mu, sigma),
  mu_link = "identity", mu_valid = function(mu) all(is.finite(mu) & mu > 0),
  extra_links = list(sigma = "log"), defaults = list(mu = 0.5, sigma = 1)
)
v <- (x - mean(x)) / sqrt(mean((x - mean(x))^2)) + 0.1
edge <- garma_fit(y ~ 1, data.frame(y = v), family = positive_mean, trace = FALSE)
messages <- character()
limits <- withCallingHandlers(
  confint(edge, 1, method = "profile"),
  warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
upper <- 0.1 + sqrt(exp(qchisq(0.95, 1) / n) - 1)
stopifnot(limits[1, 1] > 0, limits[1, 1] < 1e-3, abs(limits[1, 2] - upper) < 1e-3,
          identical(as.character(attr(limits, "status")), c("boundary", "cutoff")),
          any(grepl("ends before the cutoff", messages)),
          is.null(attr(ci, "status")), is.null(attr(p, "status")))

# Entradas invalidas e casos sem perfil.
smooth_data <- data.frame(y = x, v = seq_along(x))
smooth <- garma_fit(y ~ s(v, k = 4), smooth_data, trace = FALSE)
stopifnot(fails(confint(fit, "nada")), fails(confint(fit, 9)),
          fails(confint(fit, level = 2)),
          fails(confint(smooth, method = "profile")),
          fails(confint(garma_update(fit, test), method = "profile")))
