# R/family-unit-public.R: funcoes publicas d/p/q/r.

# ------------------------------------------------------------------------------
# Funcoes distribucionais publicas: KUM_Q.
# ------------------------------------------------------------------------------
# Densidade ou log-densidade.
dKUM_Q <- function(x, mu = 0.5, phi = 2, tau = 0.5, log = FALSE) {
  unit_density(x, mu, phi, tau, "KUM", log)
}

# Probabilidade acumulada ou de sobrevivencia, com opcao logaritmica.
pKUM_Q <- function(q, mu = 0.5, phi = 2, tau = 0.5, lower.tail = TRUE, log.p = FALSE) {
  unit_cdf(q, mu, phi, tau, "KUM", lower.tail, log.p)
}

# Quantil da cauda especificada, com entrada opcional em log.
qKUM_Q <- function(p, mu = 0.5, phi = 2, tau = 0.5, lower.tail = TRUE, log.p = FALSE) {
  unit_quantile(p, mu, phi, tau, "KUM", lower.tail, log.p)
}

# Simulacao de observacoes independentes pelo metodo da inversao.
rKUM_Q <- function(n, mu = 0.5, phi = 2, tau = 0.5) {
  unit_random(n, mu, phi, tau, "KUM")
}

# ------------------------------------------------------------------------------
# Funcoes distribucionais publicas: UW_Q.
# ------------------------------------------------------------------------------
# Densidade ou log-densidade.
dUW_Q <- function(x, mu = 0.5, s = 2, tau = 0.5, log = FALSE) {
  unit_density(x, mu, s, tau, "UW", log)
}

# Probabilidade acumulada ou de sobrevivencia, com opcao logaritmica.
pUW_Q <- function(q, mu = 0.5, s = 2, tau = 0.5, lower.tail = TRUE, log.p = FALSE) {
  unit_cdf(q, mu, s, tau, "UW", lower.tail, log.p)
}

# Quantil da cauda especificada, com entrada opcional em log.
qUW_Q <- function(p, mu = 0.5, s = 2, tau = 0.5, lower.tail = TRUE, log.p = FALSE) {
  unit_quantile(p, mu, s, tau, "UW", lower.tail, log.p)
}

# Simulacao de observacoes independentes pelo metodo da inversao.
rUW_Q <- function(n, mu = 0.5, s = 2, tau = 0.5) {
  unit_random(n, mu, s, tau, "UW")
}

# ------------------------------------------------------------------------------
# Funcoes distribucionais publicas: UO_A.
# ------------------------------------------------------------------------------
# Densidade ou log-densidade.
dUO_A <- function(x, mu = 0.5, beta = 2, log = FALSE) {
  unit_density(x, mu, beta, 0.5, "A", log)
}

# Probabilidade acumulada ou de sobrevivencia, com opcao logaritmica.
pUO_A <- function(q, mu = 0.5, beta = 2, lower.tail = TRUE, log.p = FALSE) {
  unit_cdf(q, mu, beta, 0.5, "A", lower.tail, log.p)
}

# Quantil da cauda especificada, com entrada opcional em log.
qUO_A <- function(p, mu = 0.5, beta = 2, lower.tail = TRUE, log.p = FALSE) {
  unit_quantile(p, mu, beta, 0.5, "A", lower.tail, log.p)
}

# Simulacao de observacoes independentes pelo metodo da inversao.
rUO_A <- function(n, mu = 0.5, beta = 2) {
  unit_random(n, mu, beta, 0.5, "A")
}

# ------------------------------------------------------------------------------
# Funcoes distribucionais publicas: UO_B.
# ------------------------------------------------------------------------------
# Densidade ou log-densidade.
dUO_B <- function(x, mu = 0.5, alpha = 2, log = FALSE) {
  unit_density(x, mu, alpha, 0.5, "B", log)
}

# Probabilidade acumulada ou de sobrevivencia, com opcao logaritmica.
pUO_B <- function(q, mu = 0.5, alpha = 2, lower.tail = TRUE, log.p = FALSE) {
  unit_cdf(q, mu, alpha, 0.5, "B", lower.tail, log.p)
}

# Quantil da cauda especificada, com entrada opcional em log.
qUO_B <- function(p, mu = 0.5, alpha = 2, lower.tail = TRUE, log.p = FALSE) {
  unit_quantile(p, mu, alpha, 0.5, "B", lower.tail, log.p)
}

# Simulacao de observacoes independentes pelo metodo da inversao.
rUO_B <- function(n, mu = 0.5, alpha = 2) {
  unit_random(n, mu, alpha, 0.5, "B")
}
