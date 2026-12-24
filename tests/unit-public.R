library(garmaflex)

# Confere a API publica, os construtores e os contratos das quatro familias.
cases <- list(
  list(name = "KUM_Q", family = KUM_Q(tau = 0.3),
       args = list(mu = 0.57, phi = 2.2, tau = 0.3), tau = 0.3),
  list(name = "UW_Q", family = UW_Q(tau = 0.7),
       args = list(mu = 0.57, s = 2.2, tau = 0.7), tau = 0.7),
  list(name = "UO_A", family = UO_A(),
       args = list(mu = 0.57, beta = 2.2), tau = 0.5),
  list(name = "UO_B", family = UO_B(),
       args = list(mu = 0.57, alpha = 2), tau = 0.5)
)
for (case in cases) {
  # Obtem as funcoes exportadas e os respectivos adaptadores internos.
  d <- getExportedValue("garmaflex", paste0("d", case$name))
  p <- getExportedValue("garmaflex", paste0("p", case$name))
  q <- getExportedValue("garmaflex", paste0("q", case$name))
  r <- getExportedValue("garmaflex", paste0("r", case$name))
  f <- case$family$garma_distribution
  a <- case$args
  b <- a[setdiff(names(a), "tau")]
  # Vetor de pontos e probabilidades interiores.
  x <- seq(0.1, 0.9, length.out = 31)
  prob <- c(0.001, 0.05, 0.3, 0.5, 0.7, 0.95, 0.999)
  near <- function(v, w, tol = 1e-10) isTRUE(all.equal(v, w, tolerance = tol))
  # Densidade normalizada, CDF crescente, inversao e identidade das caudas.
  stopifnot(
    abs(integrate(function(x) do.call(d, c(list(x), a)), 0, 1)$value - 1) < 1e-4,
    all(diff(do.call(p, c(list(x), a))) >= 0),
    near(do.call(d, c(list(x), a)), f$d(x, b$mu, b[[2]])),
    near(do.call(p, c(list(x), a)), f$p(x, b$mu, b[[2]])),
    near(do.call(q, c(list(prob), a)), f$q(u = prob, b$mu, b[[2]])),
    near(do.call(p, c(list(do.call(q, c(list(prob), a))), a)), prob),
    near(do.call(q, c(list(case$tau), a)), a$mu),
    near(do.call(p, c(list(a$mu), a)), case$tau),
    near(do.call(d, c(list(x), a, log = TRUE)), log(do.call(d, c(list(x), a)))),
    near(do.call(p, c(list(x), a, log.p = TRUE)), log(do.call(p, c(list(x), a)))),
    near(do.call(p, c(list(x), a)) +
           do.call(p, c(list(x), a, lower.tail = FALSE)), rep(1, length(x))),
    near(do.call(q, c(list(log(prob)), a, log.p = TRUE)),
         do.call(q, c(list(prob), a))),
    near(do.call(q, c(list(log(prob)), a, lower.tail = FALSE, log.p = TRUE)),
         do.call(q, c(list(prob), a, lower.tail = FALSE))),
    near(do.call(p, c(list(do.call(q, c(list(prob), a, lower.tail = FALSE))),
                     a, lower.tail = FALSE)), prob)
  )
  # Fronteiras, ausencias, argumentos vazios e reciclagem vetorial.
  stopifnot(
    identical(do.call(d, c(list(c(-Inf, 0, 1, Inf)), a)), rep(0, 4)),
    identical(do.call(p, c(list(c(-Inf, 0, 1, Inf)), a)), c(0, 0, 1, 1)),
    identical(do.call(p, c(list(c(0, 1)), a, lower.tail = FALSE, log.p = TRUE)), c(0, -Inf)),
    identical(do.call(q, c(list(c(0, 1)), a)), c(0, 1)),
    identical(do.call(q, c(list(c(-Inf, 0)), a, lower.tail = FALSE, log.p = TRUE)), c(1, 0)),
    identical(do.call(d, c(list(c(NA_real_, NaN)), a)), c(NA_real_, NaN)),
    identical(do.call(p, c(list(c(NA_real_, NaN)), a)), c(NA_real_, NaN)),
    identical(do.call(q, c(list(c(NA_real_, NaN)), a)), c(NA_real_, NaN)),
    is.nan(suppressWarnings(do.call(q, c(list(1.1), a)))),
    is.nan(suppressWarnings(do.call(p, c(list(0.5), modifyList(a, list(mu = 1)))))),
    is.nan(suppressWarnings(do.call(d, c(list(0.5), modifyList(a, setNames(list(0), names(a)[2])))))),
    length(do.call(p, c(list(numeric()), a))) == 0L,
    length(do.call(r, c(list(0), a))) == 0L,
    length(do.call(r, c(list(3), modifyList(a, list(mu = rep(a$mu, 5)))))) == 3L,
    near(do.call(p, c(list(0.5), modifyList(a, list(mu = c(0.3, 0.7))))),
         vapply(c(0.3, 0.7), function(m) do.call(p, c(list(0.5), modifyList(a, list(mu = m)))), 0.0))
  )
  # Simulacoes publicas, internas e pela inversao devem coincidir sob mesma semente.
  set.seed(170)
  sample <- do.call(r, c(list(100), a))
  set.seed(170)
  stopifnot(identical(sample, do.call(q, c(list(runif(100)), a))))
  set.seed(170)
  stopifnot(identical(sample, f$r(100, b$mu, b[[2]])), all(sample > 0 & sample < 1))
}

# Caudas: probabilidade inferior abaixo do menor double, mas quantil representavel.
for (name in c("KUM_Q", "UO_A", "UO_B", "UW_Q")) {
  p <- getExportedValue("garmaflex", paste0("p", name))
  q <- getExportedValue("garmaflex", paste0("q", name))
  y <- q(-900, log.p = TRUE)
  stopifnot(is.finite(y), y > 0, y < 1, abs(p(y, log.p = TRUE) + 900) < 1e-7)
}
# A cauda superior da UW pode ser avaliada sem subtracao de 1.
stopifnot(is.finite(pUW_Q(1 - .Machine$double.eps, s = 100, lower.tail = FALSE, log.p = TRUE)),
          pUW_Q(1 - .Machine$double.eps, s = 100, lower.tail = FALSE, log.p = TRUE) < -1000)
# Vetorizacao tambem no nivel quantilico das funcoes publicas.
stopifnot(max(abs(qKUM_Q(c(0.2, 0.8), mu = 0.65, tau = c(0.2, 0.8)) - 0.65)) < 1e-12,
          max(abs(qUW_Q(c(0.2, 0.8), mu = 0.65, tau = c(0.2, 0.8)) - 0.65)) < 1e-12)

# Comparacao independente com as formulas analiticas em pontos moderados.
x <- c(0.15, 0.4, 0.7, 0.95)
mu <- 0.63
tau <- 0.35
shape <- 2.4
psi <- log1p(-tau) / log1p(-mu^shape)
a <- -log(tau) / (-log(mu))^shape
alpha <- log(2) / (2 * atanh(mu^shape))
stopifnot(
  max(abs(pKUM_Q(x, mu, shape, tau) - (1 - (1 - x^shape)^psi))) < 1e-12,
  max(abs(pUW_Q(x, mu, shape, tau) - exp(-a * (-log(x))^shape))) < 1e-12,
  max(abs(pUO_A(x, mu, shape) - (1 - exp(-2 * alpha * atanh(x^shape))))) < 1e-12,
  max(abs(pUO_A(x, mu, shape) - pUO_B(x, mu, log(2)/(2*atanh(mu^shape))))) < 1e-12
)
