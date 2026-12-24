# R/family-unit.R: construtores KUM_Q, UW_Q, UO_A, UO_B e UO.

# Construtor da familia KUM_Q; preserva defaults e argumentos anteriores.
KUM_Q <- function(mu_link = "logit", tau = 0.5) {
  # Valida e fixa o nivel quantilico no objeto de familia.
  unit_validate_tau(tau)
  # Adaptadores mantem as assinaturas internas, inclusive q(u, ...).
  d_fun <- function(x, mu = 0.5, phi = 2, log = FALSE) {
    dKUM_Q(x, mu, phi, tau = tau, log = log)
  }
  p_fun <- function(q, mu = 0.5, phi = 2, lower.tail = TRUE, log.p = FALSE) {
    pKUM_Q(q, mu, phi, tau = tau, lower.tail = lower.tail, log.p = log.p)
  }
  q_fun <- function(u, mu = 0.5, phi = 2, lower.tail = TRUE, log.p = FALSE) {
    qKUM_Q(u, mu, phi, tau = tau, lower.tail = lower.tail, log.p = log.p)
  }
  r_fun <- function(n, mu = 0.5, phi = 2) {
    rKUM_Q(n, mu, phi, tau = tau)
  }
  # Registra distribuicao, ligacoes, validadores e valores iniciais.
  garma_family(
    name = if (tau == 0.5) "KUM_Q" else paste0("KUM_Q", round(100 * tau)),
    type = "Continuous",
    d = d_fun, p = p_fun, q = q_fun, r = r_fun,
    mu_link = mu_link,
    extra_links = list(phi = "log"),
    mu_valid = unit_valid,
    y_valid = unit_valid,
    defaults = list(mu = 0.5, phi = 2),
    median = if (tau == 0.5) function(mu) mu else NULL
  )
}

# Construtor da familia UW_Q; preserva defaults e argumentos anteriores.
UW_Q <- function(mu_link = "logit", tau = 0.5) {
  # Valida e fixa o nivel quantilico no objeto de familia.
  unit_validate_tau(tau)
  # Adaptadores mantem as assinaturas internas, inclusive q(u, ...).
  d_fun <- function(x, mu = 0.5, s = 2, log = FALSE) {
    dUW_Q(x, mu, s, tau = tau, log = log)
  }
  p_fun <- function(q, mu = 0.5, s = 2, lower.tail = TRUE, log.p = FALSE) {
    pUW_Q(q, mu, s, tau = tau, lower.tail = lower.tail, log.p = log.p)
  }
  q_fun <- function(u, mu = 0.5, s = 2, lower.tail = TRUE, log.p = FALSE) {
    qUW_Q(u, mu, s, tau = tau, lower.tail = lower.tail, log.p = log.p)
  }
  r_fun <- function(n, mu = 0.5, s = 2) {
    rUW_Q(n, mu, s, tau = tau)
  }
  # Registra distribuicao, ligacoes, validadores e valores iniciais.
  garma_family(
    name = if (tau == 0.5) "UW_Q" else paste0("UW_Q", round(100 * tau)),
    type = "Continuous",
    d = d_fun, p = p_fun, q = q_fun, r = r_fun,
    mu_link = mu_link,
    extra_links = list(s = "log"),
    mu_valid = unit_valid,
    y_valid = unit_valid,
    defaults = list(mu = 0.5, s = 2),
    median = if (tau == 0.5) function(mu) mu else NULL
  )
}

# Construtor da familia UO_A; preserva defaults e argumentos anteriores.
UO_A <- function(mu_link = "logit") {
  # Adaptadores mantem as assinaturas internas, inclusive q(u, ...).
  d_fun <- function(x, mu = 0.5, beta = 2, log = FALSE) {
    dUO_A(x, mu, beta, log = log)
  }
  p_fun <- function(q, mu = 0.5, beta = 2, lower.tail = TRUE, log.p = FALSE) {
    pUO_A(q, mu, beta, lower.tail = lower.tail, log.p = log.p)
  }
  q_fun <- function(u, mu = 0.5, beta = 2, lower.tail = TRUE, log.p = FALSE) {
    qUO_A(u, mu, beta, lower.tail = lower.tail, log.p = log.p)
  }
  r_fun <- function(n, mu = 0.5, beta = 2) {
    rUO_A(n, mu, beta)
  }
  # Registra distribuicao, ligacoes, validadores e valores iniciais.
  garma_family(
    name = "UO_A",
    type = "Continuous",
    d = d_fun, p = p_fun, q = q_fun, r = r_fun,
    mu_link = mu_link,
    extra_links = list(beta = "log"),
    mu_valid = unit_valid,
    y_valid = unit_valid,
    defaults = list(mu = 0.5, beta = 2),
    median = function(mu) mu
  )
}

# Construtor da familia UO_B; alpha fixo, com ligacao logaritmica.
UO_B <- function(mu_link = "logit") {
  # Adaptadores mantem as assinaturas internas, inclusive q(u, ...).
  d_fun <- function(x, mu = 0.5, alpha = 2, log = FALSE) {
    dUO_B(x, mu, alpha, log = log)
  }
  p_fun <- function(q, mu = 0.5, alpha = 2, lower.tail = TRUE, log.p = FALSE) {
    pUO_B(q, mu, alpha, lower.tail = lower.tail, log.p = log.p)
  }
  q_fun <- function(u, mu = 0.5, alpha = 2, lower.tail = TRUE, log.p = FALSE) {
    qUO_B(u, mu, alpha, lower.tail = lower.tail, log.p = log.p)
  }
  r_fun <- function(n, mu = 0.5, alpha = 2) {
    rUO_B(n, mu, alpha)
  }
  # Registra distribuicao, ligacoes, validadores e valores iniciais.
  garma_family(
    name = "UO_B",
    type = "Continuous",
    d = d_fun, p = p_fun, q = q_fun, r = r_fun,
    mu_link = mu_link,
    extra_links = list(alpha = "log"),
    mu_valid = unit_valid,
    y_valid = unit_valid,
    defaults = list(mu = 0.5, alpha = 2),
    median = function(mu) mu
  )
}

# Seletor conveniente da reparametrizacao da Unit-Omega.
UO <- function(param = c("A", "B"), mu_link = "logit") {
  # O argumento exige uma das duas reparametrizacoes reconhecidas.
  param <- match.arg(param)
  if (identical(param, "A")) UO_A(mu_link = mu_link) else UO_B(mu_link = mu_link)
}
