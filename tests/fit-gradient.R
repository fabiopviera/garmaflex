library(garmaflex)
ns <- asNamespace("garmaflex")

# Gradiente contra diferencas centrais da log-verossimilhanca, fora do otimo.
gradient_error <- function(f, par) {
  m <- ns$refilter(f, par)
  extra <- names(m$state$extra)
  x <- f$training_design$x
  g <- ns$garma_gradient(m$state, par, m$response, m$z, x, f$keep[1L],
                         f$family, ns$build_parameter_index(x, f$ar_lags, f$ma_lags, extra),
                         extra, f$ar_lags, f$ma_lags, f$ma_init, f$ma_scale,
                         f$ar_type)
  nll <- function(p) {
    s <- ns$refilter(f, p)
    k <- s$keep
    -sum(do.call(s$family$d, c(list(s$response[k], mu = s$state$mu[k]),
                               s$state$extra, list(log = TRUE))))
  }
  numeric_value <- vapply(seq_along(par), function(j) {
    h <- replace(numeric(length(par)), j, 1e-5)
    (nll(par + h) - nll(par - h)) / 2e-5
  }, numeric(1))
  stopifnot(length(g) == length(par))
  max(abs(g - numeric_value) / pmax(1, abs(numeric_value)))
}

set.seed(70)
n <- 90L
d <- data.frame(x = rnorm(n), off = rnorm(n, sd = 0.05))
d$y <- gamlss.dist::rGA(n, mu = exp(1 + 0.2 * d$x), sigma = 0.3)
d$k <- rpois(n, exp(1.5 + 0.2 * d$x))
d$u <- rKUM_Q(n, mu = plogis(0.3 + 0.2 * d$x), phi = 4)
quick <- function(...) {
  suppressWarnings(garma_fit(..., hessian = FALSE, trace = FALSE))
}
move <- function(f) coef(f) + rep_len(c(0.02, -0.01, 0.015), length(coef(f)))

# Inicializacoes, escalas MA, tipos de AR, lags esparsos e offset.
for (init in c("regression", "zero_error", "garmafit")) {
  for (scale in c("predictor", "response")) {
    for (type in c("centered", "direct")) {
      f <- quick(y ~ x + offset(off), d, family = gamlss.dist::GA,
                 ar_lags = c(1, 4), ma_lags = c(2, 3), condition = 6,
                 ma_init = init, ma_scale = scale, ar_type = type)
      stopifnot(gradient_error(f, move(f)) < 1e-4)
    }
  }
}

# Outras familias, inclusive discretas, sem AR, sem MA e com splines.
fits <- list(
  quick(y ~ x, d, ar_lags = 1, ma_lags = 1),
  quick(y ~ x, d, family = gamlss.dist::GA),
  quick(y ~ x, d, family = gamlss.dist::GA, ma_lags = 1),
  quick(k ~ x, d, family = gamlss.dist::PO, ar_lags = 1, ma_lags = 1),
  quick(k ~ x, d, family = DLS("normal"), ar_lags = 1),
  quick(u ~ x, d, family = KUM_Q(), ar_lags = 1, ma_lags = 1),
  quick(u ~ x, d, family = UO_B(), ar_lags = 1),
  quick(y ~ s(x, k = 5), d, ar_lags = 1, ma_lags = 1)
)
for (f in fits) stopifnot(gradient_error(f, move(f)) < 1e-4)

# O ajuste com gradiente semianalitico coincide com o de derivadas numericas.
numeric_control <- garma_control(gradient = "numeric", hessian = FALSE,
                                 trace = FALSE)
same_fit <- function(formula, ...) {
  a <- garma_fit(formula, d, ..., hessian = FALSE, trace = FALSE)
  b <- garma_fit(formula, d, ..., control = numeric_control)
  stopifnot(a$convergence == 0L, b$convergence == 0L,
            identical(a$gradient, "semianalytic"), identical(b$gradient, "numeric"),
            a$penalized_log_likelihood >= b$penalized_log_likelihood - 1e-5,
            isTRUE(all.equal(coef(a), coef(b), tolerance = 1e-2)))
}
same_fit(y ~ x, family = gamlss.dist::GA, ar_lags = 1)
same_fit(u ~ x, family = KUM_Q(), ar_lags = 1)
same_fit(y ~ s(x, k = 5), ar_lags = 1)
for (method in c("BFGS", "CG")) {
  o <- garma_fit(y ~ x, d, family = gamlss.dist::GA, optimizer = "optim",
                 method = method, hessian = FALSE, trace = FALSE)
  stopifnot(o$convergence == 0L)
}

# score opcional: aceito quando correto, ignorado com aviso quando errado.
maxwell <- function(score = NULL) {
  garma_family(
    name = "Maxwell",
    d = function(x, mu = 1, log = FALSE) {
      v <- log(32 / pi^2) + 2 * log(x) - 3 * log(mu) - 4 * x^2 / (pi * mu^2)
      if (log) v else exp(v)
    },
    p = function(q, mu) pgamma(4 * (q / mu)^2 / pi, shape = 1.5),
    r = function(n, mu) mu * sqrt(pi * rgamma(n, shape = 1.5) / 4),
    mu_link = "log", y_valid = function(y) all(is.finite(y) & y > 0),
    score = score
  )
}
right <- list(mu = function(y, mu) -3 / mu + 8 * y^2 / (pi * mu^3))
wrong <- list(mu = function(y, mu) -3 / mu)
fit_maxwell <- function(score) {
  garma_fit(y ~ x, d, family = maxwell(score), ar_lags = 1, hessian = FALSE,
            trace = FALSE)
}
warned <- function(expr) {
  tryCatch({
    expr
    FALSE
  }, warning = function(w) TRUE)
}
plain <- fit_maxwell(NULL)
stopifnot(!warned(fit_maxwell(right)), warned(fit_maxwell(wrong)),
          isTRUE(all.equal(coef(fit_maxwell(right)), coef(plain), tolerance = 1e-4)),
          isTRUE(all.equal(coef(suppressWarnings(fit_maxwell(wrong))), coef(plain))))
for (bad in list(function(y) y, list(function(y) y), list(sigma = function(y) y))) {
  stopifnot(inherits(try(maxwell(bad), silent = TRUE), "try-error"))
}

# Reserva perto da fronteira: diferenca lateral.
half <- function(p) if (p[1] < 0) Inf else (p[1] - 1)^2 + p[2]^2
stopifnot(isTRUE(all.equal(ns$objective_gradient(half, c(3, 2)), c(4, 4), tolerance = 1e-6)),
          isTRUE(all.equal(ns$objective_gradient(half, c(0, 2)), c(-2, 4), tolerance = 1e-4)))

# A forma antiga do Nelder-Mead continua valida, com aviso.
stopifnot(warned(garma_control(optimizer = "Nelder-Mead")))
old <- suppressWarnings(garma_fit(y ~ 1, d, optimizer = "Nelder-Mead",
                                  hessian = FALSE, trace = FALSE))
new <- garma_fit(y ~ 1, d, optimizer = "optim", method = "Nelder-Mead",
                 hessian = FALSE, trace = FALSE)
stopifnot(identical(coef(old), coef(new)), identical(old$optimizer, "optim"),
          identical(old$optim_method, "Nelder-Mead"))
