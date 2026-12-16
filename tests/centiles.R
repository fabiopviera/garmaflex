# Regressao: um p escalar e varios mu nao podem achatar a curva.
library(garmaflex)
set.seed(2026)
mu <- c(0.22, 0.36, 0.58, 0.66, 0.78, 0.91)
x <- sin(seq_len(160) / 12)

# Cada coluna deve coincidir com o calculo separado para cada instante.
verificar <- function(m, cent) {
  stopifnot(m$convergence == 0L)
  z <- garma_centiles(m, cent = cent, plot = FALSE)
  m_t <- fitted(m)[m$keep]
  stopifnot(diff(range(m_t)) > 0.01)
  ref <- vapply(cent, function(cj) {
    vapply(m_t, function(mi)
      do.call(m$family$q, c(list(cj / 100, mu = mi), m$state$extra)),
      numeric(1))
  }, numeric(length(m_t)))
  freq <- 100 * colMeans(m$response[m$keep] <= ref)
  stopifnot(max(abs(z$centiles - ref)) < 1e-10,
            max(abs(z$calibration$empirical - freq)) < 1e-9,
            all(apply(z$centiles, 1, function(row) all(diff(row) >= 0))))
  z$centiles
}

# Tau fixa o significado de mu. A probabilidade solicitada em q varia.
for (tau in c(0.25, 0.5, 0.75)) {
  familias <- list(KUM_Q(tau = tau), UW_Q(tau = tau))
  if (tau == 0.5) familias <- c(familias, list(UO_A(), UO_B()))
  for (fam in familias) {
    f <- fam$garma_distribution
    for (fun in list(f$d, f$p, f$q)) {
      ref <- vapply(mu, function(u) fun(0.4, mu = u), numeric(1))
      stopifnot(isTRUE(all.equal(fun(0.4, mu = mu), ref)))
    }
    stopifnot(all(f$q(0, mu) == 0), all(f$q(1, mu) == 1),
              max(abs(f$q(tau, mu) - mu)) < 1e-10,
              length(f$r(1, mu)) == 1L, length(f$r(0, mu)) == 0L)
    y <- f$r(length(x), mu = plogis(0.1 + 0.9 * x))
    m <- garma_fit(y ~ x, data.frame(y, x), family = fam, trace = FALSE)
    curvas <- verificar(m, c(10, 25, 50, 75, 90))
    stopifnot(max(abs(curvas[, paste0("C", tau * 100)] -
                      fitted(m)[m$keep])) < 1e-10)
  }
}

# A funcao embutida em um ajuste antigo pode dimensionar a saida por p.
m$family$q <- function(p, mu, ...) ifelse(p <= 0.5, mu / 2, mu)
invisible(verificar(m, c(10, 50, 90)))
# Familias proprias podem aceitar somente um p por chamada.
m$family$q <- function(p, mu, ...) {
  stopifnot(length(p) == 1L)
  mu * p
}
invisible(verificar(m, c(10, 50, 90)))
# Recusar explicitamente saidas malformadas ou nao finitas.
for (invalido in list(NA_real_, Inf, c(1, 2), "inv")) {
  m$family$q <- function(...) invalido
  stopifnot(inherits(try(garma_centiles(m, plot = FALSE), silent = TRUE),
                     "try-error"))
}

# Exercite a integracao com uma familia mista do gamlss.dist.
y <- gamlss.dist::rBEZI(length(x), mu = plogis(x), sigma = 12, nu = 0.15)
m <- garma_fit(y ~ x, data.frame(y, x), family = "BEZI", trace = FALSE)
invisible(verificar(m, c(10, 50, 90)))
