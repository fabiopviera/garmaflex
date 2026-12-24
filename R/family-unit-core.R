# R/family-unit-core.R: densidade, CDF, quantil e geracao em (0, 1).

# Nucleo da Kumaraswamy quantilica (forma phi).
# V = psi * [-log(1-y^phi)], F = 1-exp(-V).
kum_components <- function(y, mu, phi, tau) {
  ly <- log(y)
  # Evita que mu^phi ou y^phi arredondem prematuramente para zero.
  log_psi <- log(-log1p(-tau)) - unit_logK(phi * log(mu))
  log_v <- log_psi + unit_logK(phi * ly)
  # Log-densidade derivada do risco acumulado.
  ld <- log(phi) + log_psi + (phi - 1) * ly -
    unit_log1mexp(phi * ly) - exp(log_v)
  list(ld = ld, log_v = log_v)
}

# Nucleo da Unit-Weibull quantilica (forma s).
# V = (-log(tau)) * [log(y)/log(mu)]^s, F = exp(-V).
uw_components <- function(y, mu, s, tau) {
  ly <- log(y)
  # O calculo por diferencas de log evita formar o parametro a.
  log_v <- log(-log(tau)) + s * (log(-ly) - log(-log(mu)))
  # f = exp(-V) * V * s / [y * (-log(y))].
  ld <- log_v + log(s) - ly - log(-ly) - exp(log_v)
  # Se V transborda, a densidade tende a zero.
  ld[which(log_v == Inf)] <- -Inf
  list(ld = ld, log_v = log_v)
}

# Nucleo da Unit-Omega A, com beta fixo.
# H = 2*atanh(y^beta); V = alpha*H; S = exp(-V).
uo_A_components <- function(y, mu, beta) {
  ly <- log(y)
  lm <- log(mu)
  # Em A, alpha e induzido pela mediana condicional e por beta.
  log_alpha <- log(log(2)) - unit_logH(beta * lm)
  # Avalia o risco acumulado em escala logaritmica.
  log_v <- log_alpha + unit_logH(beta * ly)
  # Log-densidade exata da Unit-Omega A.
  ld <- log(2) + log_alpha + log(beta) + (beta - 1) * ly -
    unit_log1mexp(2 * beta * ly) - exp(log_v)
  list(ld = ld, log_v = log_v)
}

# Seleciona o nucleo matematico, compartilhado entre densidade e CDF.
unit_components <- function(y, mu, shape, tau, family) {
  switch(family,
         KUM = kum_components(y, mu, shape, tau),
         UW = uw_components(y, mu, shape, tau),
         A = uo_A_components(y, mu, shape),
         B = uo_B_components(y, mu, shape))
}

# Densidade: define zero fora do suporte aberto por convencao.
unit_density <- function(x, mu, shape, tau, family, log) {
  unit_flag(log, "log")
  unit_eval(x, mu, shape, tau, function(x, mu, shape, tau) {
    # Avalia apenas observacoes interiores e preserva os limites do suporte.
    inside <- x > 0 & x < 1
    ld <- rep(-Inf, length(x))
    if (any(inside)) {
      ld[inside] <- unit_components(x[inside], mu[inside], shape[inside],
                                    tau[inside], family)$ld
    }
    if (log) ld else exp(ld)
  })
}

# Acumulada: limites exatos e calculo direto das duas caudas.
unit_cdf <- function(q, mu, shape, tau, family, lower.tail, log.p) {
  unit_flag(lower.tail, "lower.tail")
  unit_flag(log.p, "log.p")
  unit_eval(q, mu, shape, tau, function(q, mu, shape, tau) {
    # Na UW, F = exp(-V); em KUM e UO, S = exp(-V).
    reverse <- family == "UW"
    inside <- q > 0 & q < 1
    # V tende a infinito na fronteira em que exp(-V) tende a zero.
    log_v <- ifelse(q <= 0, if (reverse) Inf else -Inf,
                    if (reverse) -Inf else Inf)
    if (any(inside)) {
      log_v[inside] <- unit_components(q[inside], mu[inside], shape[inside],
                                       tau[inside], family)$log_v
    }
    unit_probability(log_v, reverse, lower.tail, log.p)
  })
}

# Inversao da CDF a partir de log(V), evitando transformar log.p em p
# ou a probabilidade da cauda superior em 1-p.
unit_inverse <- function(log_v, mu, shape, tau, family) {
  lm <- log(mu)
  if (family == "KUM") {
    # Q = (1-exp(-V/psi))^(1/phi).
    log_psi <- log(-log1p(-tau)) - unit_logK(shape * lm)
    log_a <- log_v - log_psi
    log_y <- unit_log_complement(log_a) / shape
  } else if (family == "UW") {
    # Q = exp(-[-log(mu)]*(V/[-log(tau)])^(1/s)).
    log_y <- -exp(log(-lm) + (log_v - log(-log(tau))) / shape)
  } else if (family == "A") {
    # Q = tanh(V/(2*alpha))^(1/beta), com alpha calculado pela mediana.
    beta <- shape
    log_alpha <- log(log(2)) - unit_logH(beta * lm)
    log_y <- unit_log_tanh_exp(log_v - log(2) - log_alpha) / beta
  } else {
    # Em B, alpha e o parametro estimado e a inversao usa a coordenada log(lambda).
    log_y <- uo_B_log_inverse(log_v, mu, shape)
  }
  # Evita retornar zero ou um por arredondamento de quantis interiores.
  unit_interior(exp(log_y))
}

# Quantil: probabilidades 0 e 1 (ou -Inf e 0 em log) sao tratadas
# antes da inversao, sem corrigir artificialmente extremos teoricos.
unit_quantile <- function(p, mu, shape, tau, family, lower.tail, log.p) {
  unit_flag(lower.tail, "lower.tail")
  unit_flag(log.p, "log.p")
  unit_eval(p, mu, shape, tau, function(p, mu, shape, tau) {
    # Converte para log da cauda informada, preservando caudas extremas.
    lp <- if (log.p) p else log(p)
    inside <- is.finite(lp) & lp < 0
    # Inverte as fronteiras quando lower.tail = FALSE.
    out <- ifelse(lp == -Inf, if (lower.tail) 0 else 1,
                  if (lower.tail) 1 else 0)
    if (any(inside)) {
      a <- lp[inside]
      # Para F=exp(-V) ou S=exp(-V), usa log(-log(probabilidade)).
      # Para a cauda complementar, logK evita cancelamento e underflow.
      log_v <- if (lower.tail == (family == "UW")) log(-a) else unit_logK(a)
      out[inside] <- unit_inverse(log_v, mu[inside], shape[inside],
                                  tau[inside], family)
    }
    out
  }, probability = TRUE, log.p = log.p)
}

# Gerador por inversao: n segue a convencao de stats::runif.
# A reciclagem dos parametros nao modifica o numero de sorteios.
unit_random <- function(n, mu, shape, tau, family) {
  u <- stats::runif(n)
  size <- length(u)
  unit_quantile(u, rep_len(mu, size), rep_len(shape, size),
                rep_len(tau, size), family, TRUE, FALSE)
}
