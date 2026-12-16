library(garmaflex)
set.seed(13)
for (k in c("normal", "t", "contaminated", "power", "bs", "bst")) {
  f <- DLS(k)$garma_distribution
  y <- 0:100
  mass <- f$d(y, mu = 20, sigma = 0.3)
  stopifnot(
    all(mass >= 0),
    isTRUE(all.equal(cumsum(mass), f$p(y, mu = 20, sigma = 0.3))),
    f$p(-1) == 0, f$p(Inf) == 1,
    f$p_left(0) == 0,
    isTRUE(all.equal(f$p_left(1:20, mu = 20, sigma = 0.3), f$p(0:19, mu = 20, sigma = 0.3))),
    f$d(-1) == 0, f$d(0.5) == 0
  )
  samples <- f$r(100, mu = 20, sigma = 0.3)
  stopifnot(all(samples >= 0 & samples == floor(samples)))
}
n_dist <- DLS("normal")$garma_distribution
stopifnot(
  isTRUE(all.equal(n_dist$p(0:20, mu = 20, sigma = 0.3), plnorm(1:21, log(20), 0.3))),
  isTRUE(all.equal(n_dist$d(0:20, mu = 20, sigma = 0.3), diff(plnorm(0:21, log(20), 0.3))))
)

d <- data.frame(y = DLS("t")$garma_distribution$r(140, 30, 0.3))
m <- garma_fit(y ~ 1, d, family = DLS("t"), ar_lags = 1, trace = FALSE)
fc <- predict(m, h = 2, nsim = 100, seed = 11)
ix <- m$keep
stopifnot(
  m$convergence == 0L,
  "median" %in% names(fc),
  all(fc$median == floor(fc$median)),
  is.na(fitted(m)[1L]),
  all(fitted(m, type = "median")[ix] == ceiling(fitted(m)[ix]) - 1),
  inherits(try(predict(m, h = 2, point = "mean"), silent = TRUE), "try-error")
)

stopifnot(
  identical(names(DLS("contaminated")$parameters), c("mu", "sigma", "omega", "delta")),
  identical(names(DLS("bst")$parameters), c("mu", "sigma", "gamma")),
  identical(names(DLS("bst", estimate = c("gamma", "df"))$parameters), c("mu", "sigma", "gamma", "df"))
)

fixed <- DLS("power", xi = -0.5, estimate = character(0))
free <- DLS("power", xi = -0.2)
d <- data.frame(y = fixed$garma_distribution$r(220, 30, 0.3))
fit_fixed <- garma_fit(y ~ 1, d, family = fixed, trace = FALSE)
fit_free <- garma_fit(y ~ 1, d, family = free, trace = FALSE)
stopifnot(
  fit_free$convergence == 0L,
  logLik(fit_free) >= logLik(fit_fixed) - 1e-6,
  attr(logLik(fit_free), "df") == attr(logLik(fit_fixed), "df") + 1L,
  is.finite(coef(fit_free)[["link:xi"]])
)
manual <- free$garma_distribution$d(
  d$y, mu = fitted(fit_free), sigma = fit_free$state$extra$sigma,
  xi = fit_free$state$extra$xi, log = TRUE
)
stopifnot(
  isTRUE(all.equal(sum(manual), as.numeric(logLik(fit_free)))),
  all(is.finite(residuals(fit_free))),
  all(is.finite(residuals(fit_free, type = "cox-snell", seed = 5))),
  all(is.finite(predict(fit_free, h = 2, nsim = 100, seed = 3)$median))
)
