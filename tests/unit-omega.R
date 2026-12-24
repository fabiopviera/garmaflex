library(garmaflex)
set.seed(303)

# 1) Verifica equivalencia exata entre UO_A e UO_B sob alpha = log(2)/(2*atanh(mu^beta))
mu0 <- 0.35
beta0 <- 2.5
alpha0 <- log(2)/(2*atanh(mu0^beta0))
y_pts <- seq(0.05, 0.95, length.out = 25)

fA <- UO_A()$garma_distribution
fB <- UO_B()$garma_distribution
fW <- UW_Q(tau = 0.5)$garma_distribution

stopifnot(
  isTRUE(all.equal(fA$d(y_pts, mu = mu0, beta = beta0, log = TRUE),
                   fB$d(y_pts, mu = mu0, alpha = alpha0, log = TRUE),
                   tolerance = 1e-12)),
  isTRUE(all.equal(fA$p(y_pts, mu = mu0, beta = beta0),
                   fB$p(y_pts, mu = mu0, alpha = alpha0),
                   tolerance = 1e-12)),
  isTRUE(all.equal(fA$p(mu0, mu = mu0, beta = beta0), 0.5, tolerance = 1e-12)),
  isTRUE(all.equal(fB$p(mu0, mu = mu0, alpha = alpha0), 0.5, tolerance = 1e-12)),
  isTRUE(all.equal(fW$p(mu0, mu = mu0, s = 2.0), 0.5, tolerance = 1e-12)),
  isTRUE(all.equal(fA$p(fA$q(c(0.01, 0.5, 0.99), mu = mu0, beta = beta0),
                        mu = mu0, beta = beta0),
                   c(0.01, 0.5, 0.99), tolerance = 1e-10)),
  isTRUE(all.equal(fB$p(fB$q(c(0.01, 0.5, 0.99), mu = mu0, alpha = alpha0),
                        mu = mu0, alpha = alpha0),
                   c(0.01, 0.5, 0.99), tolerance = 1e-10)),
  isTRUE(all.equal(fW$p(fW$q(c(0.01, 0.5, 0.99), mu = mu0, s = 2.0),
                        mu = mu0, s = 2.0),
                   c(0.01, 0.5, 0.99), tolerance = 1e-10))
)

# 2) Verifica ajuste GARMA, residuos (quantilico e Cox-Snell) e centis com UO_A, UO_B e UW_Q
d <- data.frame(y = fA$r(160, mu = 0.6, beta = 2.5))
fitA <- garma_fit(y ~ 1, d, family = UO("A"), ar_lags = 1, trace = FALSE)
fitB <- garma_fit(y ~ 1, d, family = UO("B"), ar_lags = 1, trace = FALSE)
fitW <- garma_fit(y ~ 1, d, family = UW_Q(),  ar_lags = 1, trace = FALSE)

stopifnot(
  fitA$convergence == 0L,
  fitB$convergence == 0L,
  fitW$convergence == 0L,
  all(is.finite(residuals(fitA, type = "cox-snell")[fitA$keep])),
  all(is.finite(residuals(fitB, type = "cox-snell")[fitB$keep])),
  all(is.finite(residuals(fitW, type = "cox-snell")[fitW$keep])),
  inherits(garma_centiles(fitA, cent = c(10, 50, 90), plot = FALSE), "garma_centiles"),
  inherits(garma_centiles(fitB, cent = c(10, 50, 90), plot = FALSE), "garma_centiles")
)
