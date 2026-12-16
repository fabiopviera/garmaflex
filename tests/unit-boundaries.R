library(garmaflex)

# Forca parametros condicionais proximos de ambos os extremos, sem
# alterar os coeficientes estimados. A versao 0.3.0 falhava no primeiro
# caminho de UO_A e KUM_Q mesmo com as duas raizes AR admissiveis.
for (fam in list(UO_A(), KUM_Q(), UO_B(), UW_Q())) {
  set.seed(40)
  f <- fam$garma_distribution
  train <- data.frame(y = f$r(180, mu = 0.5), off = 0)
  fit <- garma_fit(y ~ 1 + offset(off), train, family = fam, ar_lags = 1:2,
                   hessian = FALSE, trace = FALSE)
  future <- data.frame(off = rep(c(28, -28), 5))
  rng <- .Random.seed
  plug <- predict(fit, future, h = 10, method = "plugin")
  sims <- simulate(fit, newdata = future, h = 10, nsim = 100, seed = 2026)
  fc <- predict(fit, future, h = 10, method = "simulation", point = "median",
                nsim = 100, seed = 2026)
  stopifnot(
    fit$convergence == 0L, all(Mod(fit$roots$ar) > 1),
    min(plug$mu) < 1e-10, max(plug$mu) > 1 - 1e-10,
    identical(dim(sims), c(10L, 100L)), all(is.finite(sims)),
    all(sims > 0 & sims < 1), identical(rng, .Random.seed),
    identical(sims, simulate(fit, newdata = future, nsim = 100, seed = 2026)),
    isTRUE(all.equal(fc$median, apply(sims, 1, median), tolerance = 1e-14)),
    all(fc$lower > 0 & fc$lower <= fc$median),
    all(fc$median <= fc$upper & fc$upper < 1)
  )

  # Nao trocar a massa da cauda por novos sorteios. Para probabilidades
  # interiores o inverso deve ser finito. Os extremos teoricos sao exatos.
  for (mu in c(1e-300, 1 - .Machine$double.eps / 2)) {
    set.seed(2026)
    y <- f$r(100, mu = mu)
    set.seed(2026)
    stopifnot(
      all(y > 0 & y < 1), all(is.finite(qlogis(y))),
      identical(y, f$q(runif(100), mu = mu)),
      identical(f$q(c(0, 1), mu = mu), c(0, 1)),
      abs(f$p(mu, mu = mu) - 0.5) < 1e-11,
      is.finite(f$d(mu, mu = mu, log = TRUE))
    )
  }

  # Os dados de treino continuam sujeitos ao suporte aberto.
  for (boundary in 0:1) {
    bad <- data.frame(y = c(boundary, train$y))
    stopifnot(inherits(try(garma_fit(y ~ 1, bad, family = fam, trace = FALSE),
                           silent = TRUE), "try-error"))
  }
}

# O ajuste numerico nao mascara valores invalidos fora do suporte.
fit$family$r <- function(n, ...) 1.01
stopifnot(inherits(try(simulate(fit, newdata = future), silent = TRUE), "try-error"))

# Em KUM_Q, mu^phi pode ser zero em precisao dupla sem que Q(tau) seja zero.
f <- KUM_Q(tau = 0.35)$garma_distribution
mu <- 1e-80
stopifnot(abs(f$q(0.35, mu, phi = 8) / mu - 1) < 1e-12,
          abs(f$p(mu, mu, phi = 8) - 0.35) < 1e-12)

# Um gerador fornecido pelo usuario que devolva exatamente 1 deve
# continuar sendo rejeitado, mesmo se substituir o de uma familia nativa.
fit$family$r <- function(n, ...) 1
stopifnot(inherits(try(simulate(fit, newdata = future), silent = TRUE), "try-error"))
