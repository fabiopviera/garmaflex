library(garmaflex)

# Compara vetores numericos sem depender de nomes/atributos auxiliares.
near <- function(a, b, tol = 1e-11) {
  isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
}

# Referencia independente: aplica os somatorios explicitamente, instante a
# instante, sem reutilizar o filtro, a funcao objetivo ou o codigo de previsao.
# O argumento kappa e 1 para centered e 0 para direct.
reference_path <- function(b, z, y, ar, ma, al, ml, first, inv,
                           init = "regression", scale = "predictor",
                           kappa = 1, mode = "fit", eta = NULL, mu = NULL,
                           draw = NULL, transform = identity) {
  if (is.null(eta)) {
    eta <- b
    initial <- seq_len(first - 1L)
    if (init == "garmafit") eta[initial] <- 0
    if (init == "zero_error" && scale == "predictor") eta[initial] <- z[initial]
  }
  if (is.null(mu)) {
    mu <- inv(eta)
    if (init == "zero_error" && scale == "response") mu[seq_len(first - 1L)] <- y[seq_len(first - 1L)]
  }
  for (t in seq.int(first, length(b))) {
    a <- sum(ar * (z[t - al] - kappa * b[t - al]))
    innov <- if (scale == "predictor") z[t - ml] - eta[t - ml] else y[t - ml] - mu[t - ml]
    eta[t] <- b[t] + a + sum(ma * innov)
    mu[t] <- inv(eta[t])
    if (mode == "plugin") {
      z[t] <- eta[t]
      y[t] <- mu[t]
    } else if (mode == "simulation") {
      y[t] <- draw(mu[t])
      z[t] <- transform(y[t])
    }
  }
  list(eta = eta, mu = mu, y = y)
}

# 1. Compara os tres caminhos do filtro, com lags esparsos, preditor
# sistematico variavel, duas escalas e as tres inicializacoes MA.
n <- 43L
first <- 7L
ix <- seq.int(first, n)
b <- 0.35 + 0.13 * sin(seq_len(n)/4) + 0.002 * seq_len(n)
y <- rep(c(1, 3, 2, 4, 2), length.out = n)
z <- log(y)
al <- c(1L, 4L)
ml <- c(2L, 5L)
phi <- c(0.25, -0.08)
theta <- c(0.12, -0.06)
fam <- garmaflex:::resolve_family("PO")
for (type in c("centered", "direct")) {
  kappa <- as.integer(type == "centered")
  for (init in c("regression", "zero_error", "garmafit", "baseline", "backcast")) {
    for (scale in c("predictor", "response")) {
      for (has_ma in c(FALSE, TRUE)) {
        lags_ma <- if (has_ma) ml else integer()
        coefs_ma <- if (has_ma) theta else numeric()
        expected <- reference_path(b, z, y, phi, coefs_ma, al, lags_ma,
                                   first, exp, init, scale, kappa)
        actual <- garmaflex:::walk_garma(b, z, y, ar = phi, ma = coefs_ma,
          ar_lags = al, ma_lags = lags_ma, first = first,
          family = fam, ma_init = init, ma_scale = scale, ar_type = type)
        stopifnot(near(expected$eta[ix], actual$eta[ix]))
        if (!is.null(actual$mu)) stopifnot(near(expected$mu[ix], actual$mu[ix]))
      }
    }
  }
}
# Sem AR, a opcao nao altera o filtro, inclusive com MA.
p1 <- garmaflex:::walk_garma(b, z, y, ma = theta, ma_lags = ml, first = first,
                             family = fam, ar_type = "centered")
p2 <- garmaflex:::walk_garma(b, z, y, ma = theta, ma_lags = ml, first = first,
                             family = fam, ar_type = "direct")
stopifnot(identical(p1, p2))
# Com intercepto constante e inovacoes iniciais iguais, a transformacao
# dos interceptos induz trajetorias equivalentes; nao presume equivalencia
# quando a inicializacao por regressao difere.
bc <- rep(0.7, n)
bd <- bc * (1 - sum(phi))
for (init in c("zero_error", "garmafit")) {
  for (scale in c("predictor", "response")) {
    a <- garmaflex:::walk_garma(bc, z, y, phi, theta, al, ml, first,
      fam, ma_init = init, ma_scale = scale, ar_type = "centered")
    d <- garmaflex:::walk_garma(bd, z, y, phi, theta, al, ml, first,
      fam, ma_init = init, ma_scale = scale, ar_type = "direct")
    stopifnot(near(a$eta[ix], d$eta[ix]))
  }
}

# 2. Gera dados gaussianos de uma recursao direta com covariavel e offset.
set.seed(703)
n <- 240L
dat <- data.frame(x = rnorm(n), off = runif(n, -0.15, 0.15))
b <- 0.3 + 0.65 * dat$x + dat$off
dat$y <- b
innov <- numeric(n)
for (t in 4:n) {
  eta <- b[t] + 0.32*dat$y[t-1L] + 0.08*dat$y[t-3L] + 0.16*innov[t-2L]
  innov[t] <- rnorm(1, sd = 0.45)
  dat$y[t] <- eta + innov[t]
}
formula <- y ~ x + offset(off)
fit <- garma_fit(formula, dat, family = "NO", ar_lags = c(1,3), ma_lags = 2,
                  ar_type = "direct", ma_init = "garmafit", condition = 6,
                  trace = FALSE)
stopifnot(fit$convergence == 0L, identical(fit$ar_type, "direct"),
          identical(summary(fit)$ar_type, "direct"),
          identical(garma_diagnostics(fit, plot = FALSE)$ar_type, "direct"),
          any(grepl("AR specification: direct", capture.output(print(fit)), fixed = TRUE)),
          nobs(fit) == n - 6L, all(is.finite(vcov(fit))))
# Reconstrucao independente da log-verossimilhanca na solucao estimada.
b <- drop(model.matrix(~ x, dat) %*% fit$beta) + dat$off
ref <- reference_path(b, dat$y, dat$y, fit$ar, fit$ma, fit$ar_lags,
                      fit$ma_lags, fit$condition + 1L, identity,
                      init = fit$ma_init, kappa = 0)
i <- fit$keep
ll <- sum(dnorm(dat$y[i], ref$eta[i], fit$state$extra$sigma, log = TRUE))
stopifnot(near(fit$state$eta[i], ref$eta[i]), near(logLik(fit), ll))

# Compatibilidade: centered explicito e default sao numericamente identicos.
m0 <- garma_fit(formula, dat, family = "NO", ar_lags = 1, condition = 6,
                 hessian = FALSE, trace = FALSE)
mc <- garma_fit(formula, dat, family = "NO", ar_lags = 1, condition = 6,
                 ar_type = "centered", hessian = FALSE, trace = FALSE)
stopifnot(identical(m0$ar_type, "centered"), identical(coef(m0), coef(mc)),
          identical(logLik(m0), logLik(mc)))
stopifnot(inherits(try(garma_fit(formula, dat, ar_type = "invalid"), silent = TRUE), "try-error"))

# 3. Previsao plug-in e simulacao futuras, comparadas com iteracao manual,
# nas duas escalas MA e em familia nao gaussiana com link nao linear.
# Simula Poisson sob AR direto e covariavel variavel.
set.seed(715)
d <- data.frame(x = rnorm(n, sd = 0.6), off = runif(n, -0.1, 0.1))
b <- 0.9 + 0.22*d$x + d$off
d$y <- rpois(n, exp(b))
for (t in 2:n) d$y[t] <- rpois(1, exp(b[t] + 0.26*log(max(d$y[t-1L],0.1))))
future <- data.frame(x = c(0.2, -0.3, 0.9, -0.6, 0.1), off = c(0.05, 0.1, -0.1, 0, 0.05))
h <- nrow(future)
for (scale in c("predictor", "response")) {
  m <- garma_fit(formula, d, family = "PO", ar_lags = c(1,3), ma_lags = 2,
                  ar_type = "direct", ma_scale = scale, ma_init = "zero_error",
                  condition = 6, trace = FALSE, hessian = FALSE)
  stopifnot(m$convergence == 0L)
  # Referencia usa historico completo e nao apenas a janela usada pelo pacote.
  b <- c(m$state$b, drop(model.matrix(~ x, future) %*% m$beta) + future$off)
  z <- c(log(pmax(d$y, 0.1)), rep(NA_real_, h))
  y <- c(d$y, rep(NA_real_, h))
  eta <- c(m$state$eta_raw, rep(NA_real_, h))
  mu <- c(m$state$mu_raw, rep(NA_real_, h))
  expected <- reference_path(b, z, y, m$ar, m$ma, m$ar_lags,
    m$ma_lags, n+1L, exp, scale = scale, kappa = 0,
    mode = "plugin", eta = eta, mu = mu)
  rng <- .Random.seed
  actual <- predict(m, future, method = "plugin")
  stopifnot(near(actual$eta, tail(expected$eta,h)),
            near(actual$mu, tail(expected$mu,h)), identical(rng,.Random.seed))
  paths <- simulate(m, nsim = 3L, seed = 10, newdata = future)
  stopifnot(identical(rng,.Random.seed))
  set.seed(10)
  expected_sim <- replicate(3L, tail(reference_path(b, z, y, m$ar, m$ma,
    m$ar_lags, m$ma_lags, n+1L, exp, scale = scale, kappa = 0,
    mode = "simulation", eta = eta, mu = mu, draw = function(mu) rpois(1,mu),
    transform = function(y) log(pmax(y, 0.1)))$y, h))
  stopifnot(near(paths, expected_sim))
}
# Leitura de um objeto antigo sem ar_type mantem previsao centrada.
old <- mc
old$ar_type <- NULL
stopifnot(identical(predict(mc, future, method = "plugin"), predict(old, future, method = "plugin")),
          identical(simulate(mc, nsim = 2L, seed = 9, newdata = future),
                    simulate(old, nsim = 2L, seed = 9, newdata = future)),
          identical(summary(old)$ar_type, "centered"))

# 4. Bootstrap: verifica simulacao e reajuste com referencia independente.
# Normal continua: residuos nao consomem RNG. Usa a mesma amostra inicial
# e os mesmos coeficientes de partida em cada reajuste publico.
rng <- .Random.seed
env <- garma_envelope(fit, nsim = 3, seed = 19, plot = FALSE, type = "normal")
stopifnot(identical(env$ar_type, "direct"), env$valid == 3L, identical(rng, .Random.seed))
set.seed(19)
ordered <- replicate(3L, {
  sim_y <- reference_path(fit$state$b, fit$z, fit$response, fit$ar, fit$ma,
      fit$ar_lags, fit$ma_lags, fit$condition+1L, identity, kappa = 0,
      mode = "simulation", eta = fit$state$eta_raw, mu = fit$state$mu_raw,
      draw = function(mu) do.call(fit$family$r, c(list(1L, mu = mu), fit$state$extra)))$y
  dd <- dat
  dd$y <- sim_y
  rep_fit <- garma_fit(formula, dd, family = "NO", ar_lags = fit$ar_lags,
    ma_lags = fit$ma_lags, ar_type = "direct", condition = fit$condition,
    ma_init = fit$ma_init, ma_scale = fit$ma_scale, start = coef(fit),
    optimizer = fit$optimizer, control = fit$training_design$control,
    trace = FALSE, hessian = FALSE)
  stopifnot(rep_fit$convergence == 0L)
  sort(residuals(rep_fit)[rep_fit$keep])
})
bounds <- t(apply(ordered, 1, quantile, probs = c(0.025, 0.5, 0.975)))
stopifnot(near(as.matrix(env$panels$normal[c("lower","median","upper")]), bounds, 1e-4))

# 5. Selecao cruza tipos AR e defasagens e refaz o candidato selecionado.
sel <- garma_select(formula, dat, family = "NO", ar_grid = list(integer(),1L),
   ma_grid = list(integer()), ar_type = c("centered","direct"), condition = 6,
   hessian = FALSE)
stopifnot(nrow(sel$table) == 4L, all(sel$table$nobs == n-6L),
          identical(sort(unique(sel$table$ar_type)), c("centered","direct")),
          inherits(sel$best, "garmaflex"), sel$best$ar_type == sel$table$ar_type[1L])
static <- sel$table[sel$table$ar_lags == "none", ]
stopifnot(near(static$logLik[1L], static$logLik[2L]))
only_direct <- garma_select(formula, dat, family = "NO", ar_grid = list(1L),
   ma_grid = list(integer()), ar_type = "direct", condition = 6, hessian = FALSE)
stopifnot(all(only_direct$table$ar_type == "direct"), only_direct$best$ar_type == "direct")
stopifnot(inherits(try(garma_select(formula, dat, ar_type = c("direct","invalid")), silent = TRUE), "try-error"))
# Candidatos falhos tambem registram sua especificacao.
bad <- garma_select(formula, dat, ar_grid = list(c(1L,1L)),
    ma_grid = list(integer()), ar_type = c("centered","direct"),
    refit_best = FALSE)
stopifnot(nrow(bad$table) == 2L, all(nzchar(bad$table$error)), all(!bad$table$eligible))

# 6. Splines: o preditor b completo e usado na estimacao e previsao direta.
set.seed(420)
sdat <- data.frame(x = seq(0,1,length.out = 180))
sdat$y <- sin(2*pi*sdat$x) + rnorm(nrow(sdat), sd = 0.3)
sm <- garma_fit(y ~ s(x,k=6,bs="cr"), sdat, ar_lags = 1,
                ar_type = "direct", sp = 1, condition = 5, trace = FALSE)
stopifnot(sm$convergence == 0L, identical(sm$ar_type,"direct"),
          is.finite(AIC(sm)), nrow(smooth_effects(sm)) > 0L)
expected <- sm$state$b[sm$keep] + unname(sm$ar)*sdat$y[sm$keep-1L]
stopifnot(near(fitted(sm,"link")[sm$keep], expected))
sf <- data.frame(x = c(0.2,0.6,0.9))
base_future <- garmaflex:::future_baseline(sm, garmaflex:::future_design(sm, sf, nrow(sf)))
expected <- numeric(nrow(sf))
prev <- tail(sdat$y,1)
for (j in seq_along(expected)) {
  expected[j] <- base_future[j] + unname(sm$ar)*prev
  prev <- expected[j]
}
stopifnot(near(predict(sm, sf, method = "plugin")$eta, expected))
