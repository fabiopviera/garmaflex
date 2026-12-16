library(garmaflex)
set.seed(19)
n <- 90
d <- data.frame(x = rnorm(n), off = rnorm(n, sd = 0.1))
d$y <- rpois(n, exp(1 + 0.2 * d$x + d$off))
m <- garma_fit(y ~ x + offset(off), d, family = "PO", ar_lags = 5,
               ma_lags = 2, condition = 6, hessian = FALSE, trace = FALSE)
rm(d)
rng <- .Random.seed
env <- garma_envelope(m, type = "both", nsim = 6, seed = 123, plot = FALSE)
stopifnot(
  identical(rng, .Random.seed),
  env$valid == 6L,
  nrow(env$panels$normal) == n - 6L,
  all(env$panels$normal$lower <= env$panels$normal$upper),
  identical(sort(abs(env$panels$normal$residuals)), env$panels[["half-normal"]]$residuals)
)

# Testa aleatorizacao nos atomos 0 e 1 de familia mista BEINF.
d <- data.frame(y = gamlss.dist::rBEINF(n, mu = 0.5, sigma = 0.15, nu = 0.4, tau = 0.4))
mix <- garma_fit(y ~ 1, d, family = "BEINF", hessian = FALSE, trace = FALSE)
r <- residuals(mix, seed = 7)
par <- c(list(mu = fitted(mix)), mix$state$extra)
right <- do.call(gamlss.dist::pBEINF, c(list(d$y), par))
at <- d$y %in% c(0, 1)
left <- right - at * do.call(gamlss.dist::dBEINF, c(list(d$y), par))
stopifnot(
  all(c(0, 1) %in% d$y),
  all(pnorm(r) >= left - 1e-12),
  all(pnorm(r) <= right + 1e-12),
  any(pnorm(r)[at] < right[at])
)
mix_env <- garma_envelope(mix, nsim = 3, seed = 123, plot = FALSE)
stopifnot(mix_env$valid == 3L)

for (panel in names(env$panels)) {
  p <- env$panels[[panel]]
  stopifnot(
    identical(sort(p$index), seq.int(7L, n)),
    identical(env$outside[[panel]], p[p$residuals < p$lower | p$residuals > p$upper, ]),
    identical(sort(p$signed_residual), env$panels$normal$residuals)
  )
}
