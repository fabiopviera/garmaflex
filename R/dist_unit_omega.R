# ==============================================================================
# ARQUIVO: R/dist_unit_omega.R
# OBJETIVO: Implementar familias continuas no suporte aberto (0, 1) usando
#           apenas R base e aritmetica numericamente estavel (sem cancelamento
#           catastrofico em caudas extremas):
#             1) UO_A() — Unit-Omega na mediana (reparametrizacao A: mu, beta)
#             2) UO_B() — Unit-Omega na mediana (reparametrizacao B: mu, lambda)
#             3) UO()   — Atalho conveniente para escolher param = "A" ou "B"
#             4) UW_Q() — Unit-Weibull quantilica (padrao mediana: tau = 0.5)
#
# NOTA MATEMATICA (Unit-Omega):
#   Sobrevivencia base:
#     S(y | alpha, beta) = exp(-alpha * H(y, beta)),  y in (0, 1),
#   onde H(y, beta) = log((1 + y^beta) / (1 - y^beta)) = 2 * atanh(y^beta).
#
#   Reparametrizacao A (mediana mu in (0, 1) e forma beta > 0):
#     S(mu) = 1/2  ==>  alpha(mu, beta) = log(2) / H(mu, beta).
#
#   Reparametrizacao B (mediana mu in (0, 1) e coordenada lambda > 0):
#     lambda = -log(tanh(log(2) / (2 * alpha)))
#     ==> alpha(lambda) = log(2) / H(exp(-lambda), 1)  [independe de mu!]
#     ==> beta(mu, lambda) = lambda / (-log(mu)).
# ==============================================================================

# O suporte de mu e de y e aberto, mesmo com um link personalizado.
unit_valid <- function(x) all(is.finite(x) & x > 0 & x < 1)

# ifelse() usa o comprimento da condicao, mesmo quando mu e vetorial.
# Expanda o primeiro argumento antes de tratar o suporte de d, p e q.
unit_argument <- function(x, mu, shape) {
  if (!length(x) || !length(mu) || !length(shape)) return(numeric())
  n <- max(length(x), length(mu), length(shape))
  if (length(x) == n) x else rep_len(x, n)
}

# A inversao de uma probabilidade interior pode arredondar para 0 ou 1.
# Substitui apenas essas igualdades pelo vizinho representavel no suporte.
# Nao ha rejeicao nem novo sorteio: mantem-se o fluxo de numeros aleatorios.
# Valores interiores, fora de [0,1] e nao finitos permanecem inalterados.
unit_interior <- function(x) {
  x[x == 0] <- .Machine$double.xmin * .Machine$double.eps
  x[x == 1] <- 1 - .Machine$double.eps / 2
  x
}

# Nas familias unitarias antigas, r e y_valid foram criados juntos no
# construtor do pacote. Conferir a origem protege funcoes sobrescritas
# pelo usuario, mesmo que o identificador da familia seja o mesmo.
legacy_unit_generator <- function(family) {
  env <- environment(family$r)
  identical(family$type, "Continuous") &&
    grepl("^(UO_[AB]|(KUM_Q|UW_Q)[0-9]*)$", family$id) &&
    !is.null(env) && identical(env, environment(family$y_valid)) &&
    identical(parent.env(env), environment(KUM_Q))
}

# ------------------------------------------------------------------------------
# Funcao auxiliar interna 1: unit_log1mexp(x)
# Calcula log(1 - exp(x)) para x < 0 sem perda de precisao (Machler, 2012):
#   - para x < -log(2) : usa log1p(-exp(x))  (exp(x) < 0.5, longe de 1);
#   - para x >= -log(2): usa log(-expm1(x))  (evita cancelamento em 1 - exp(x)).
# ------------------------------------------------------------------------------
unit_log1mexp <- function(x) {
  # Aloca vetor de saida preservando o comprimento de x.
  out <- x
  # Identifica os elementos abaixo do ponto de corte otimo -log(2).
  idx <- is.finite(x) & (x < -log(2))
  # Identifica os elementos no ramo superior [-log(2), 0].
  upper <- is.finite(x) & !idx
  # Avalia o ramo inferior via log1p(-exp(x)).
  if (any(idx)) {
    out[idx] <- log1p(-exp(x[idx]))
  }
  # Avalia o ramo superior via log(-expm1(x)).
  if (any(upper)) {
    out[upper] <- log(-expm1(x[upper]))
  }
  # Se x e -Inf, exp(x) e exatamente zero.
  out[x == -Inf] <- 0
  # Retorna log(1 - exp(x)).
  out
}

# ------------------------------------------------------------------------------
# Funcao auxiliar interna 2: unit_logH(u)
# Calcula log(H(y, beta)) em funcao de u = beta * log(y) < 0, onde
#   H = log((1 + exp(u)) / (1 - exp(u))) = log1p(exp(u)) - log1mexp(u).
# Para u <= -30, exp(u) < 1e-13 e H = 2 * exp(u) + O(exp(3*u)), portanto
# log(H) = u + log(2) com precisao de maquina (evita underflow de exp(u)).
# ------------------------------------------------------------------------------
unit_logH <- function(u) {
  # Aproximacao assintotica exata em precisao dupla para u <= -30.
  out <- u + log(2)
  # Para u > -30, avalia a formula exata sem subtracoes instaveis.
  idx <- is.finite(u) & (u > -30)
  if (any(idx)) {
    # Como unit_log1mexp(u) < 0, a diferenca soma dois termos positivos.
    out[idx] <- log(log1p(exp(u[idx])) - unit_log1mexp(u[idx]))
  }
  # Retorna log(H(u)).
  out
}

# ------------------------------------------------------------------------------
# Funcao auxiliar interna 3: unit_logK(u)
# Calcula log(-log(1 - exp(u))) para u < 0 (usado em familias como Kumaraswamy).
# Para u <= -36, -log(1 - exp(u)) ~ exp(u), logo log(-log(1 - exp(u))) ~ u.
# ------------------------------------------------------------------------------
unit_logK <- function(u) {
  # Aproximacao assintotica para u muito negativo.
  out <- u
  # Para u > -36, usa unit_log1mexp() para evitar cancelamento.
  idx <- is.finite(u) & (u > -36)
  if (any(idx)) {
    out[idx] <- log(-unit_log1mexp(u[idx]))
  }
  # Retorna log(-log(1 - exp(u))).
  out
}

# ------------------------------------------------------------------------------
# Funcao auxiliar interna 4: unit_log_tanh_exp(u)
# Calcula log(tanh(exp(u))) de forma estavel em toda a reta real:
#   - u <= -20 : tanh(exp(u)) ~ exp(u)           ==> log(tanh) ~ u;
#   - -20 < u < 5: tanh(x) = (1 - e^{-2x}) / (1 + e^{-2x})
#                  ==> log(tanh(x)) = log1mexp(-2x) - log1p(exp(-2x));
#   - u >= 5   : 2*exp(u) > 296, exp(-2x) < 1e-128 ==> log(tanh) = 0 (sem overflow).
# ------------------------------------------------------------------------------
unit_log_tanh_exp <- function(u) {
  # Inicializa com 0 (limite exato para u >= 5, evitando overflow de exp(u)).
  out <- numeric(length(u))
  # Propaga eventuais NAs ou NaNs de entrada.
  out[!is.finite(u)] <- NA_real_
  # Ramo de cauda inferior (u <= -20 ou -Inf): log(tanh(exp(u))) = u.
  small <- !is.na(u) & (u <= -20)
  if (any(small)) {
    out[small] <- u[small]
  }
  # Ramo intermediario (-20 < u < 5): formula exata sem perda de digitos perto de 1.
  mid <- is.finite(u) & (u > -20) & (u < 5)
  if (any(mid)) {
    x <- exp(u[mid])
    out[mid] <- unit_log1mexp(-2 * x) - log1p(exp(-2 * x))
  }
  # Ramo superior finito (u >= 5 ou +Inf): ja esta preenchido com 0.
  large <- !is.na(u) & (u >= 5)
  if (any(large)) {
    out[large] <- 0
  }
  # Retorna log(tanh(exp(u))).
  out
}

# ------------------------------------------------------------------------------
# Funcao auxiliar interna 5: unit_logalpha_B(lambda)
# Na reparametrizacao B da Unit-Omega, alpha depende apenas de lambda > 0:
#   log(alpha) = log(log(2)) - logH(-lambda).
# ------------------------------------------------------------------------------
unit_logalpha_B <- function(lambda) {
  log(log(2)) - unit_logH(-lambda)
}

# ------------------------------------------------------------------------------
# Nucleo interno da Unit-Omega: calcula (log-densidade, log-sobrevivencia)
# compartilhado pelas reparametrizacoes A (param = "A") e B (param = "B").
# ------------------------------------------------------------------------------
uo_log_dens_surv <- function(y, mu, shape, param = c("A", "B")) {
  y <- unit_argument(y, mu, shape)
  # Valida qual reparametrizacao esta sendo avaliada.
  param <- match.arg(param)
  # Identifica observacoes estritamente dentro do suporte aberto (0, 1).
  ok <- is.finite(y) & (y > 0) & (y < 1)
  # Substitui pontos fora de (0, 1) por 0.5 temporariamente para evitar NaNs.
  y_safe <- ifelse(ok, y, 0.5)
  # Logaritmos da observacao e da mediana condicional.
  ly <- log(y_safe)
  lm <- log(mu)
  # Constante log(2) que fixa a mediana em S(mu) = 1/2.
  L <- log(2)

  # Recupera (beta, log(alpha)) conforme a reparametrizacao escolhida:
  #   - "A": shape e o proprio beta > 0; log(alpha) = log(log 2) - logH(beta * log(mu))
  #   - "B": shape e lambda > 0; beta = lambda / (-log(mu)); log(alpha) = logalpha_B(lambda)
  if (identical(param, "A")) {
    beta <- shape
    log_alpha <- log(L) - unit_logH(beta * lm)
  } else {
    beta <- shape / (-lm)
    log_alpha <- unit_logalpha_B(shape)
  }

  # Avalia o risco acumulado v(y) = alpha * H(y, beta) = exp(log_alpha + logH(beta * ly)).
  v <- exp(log_alpha + unit_logH(beta * ly))
  # Log-densidade exata: log(2) + log(alpha) + log(beta) + (beta - 1)*log(y) - log(1 - y^{2*beta}) - v.
  ld <- log(2) + log_alpha + log(beta) + (beta - 1) * ly - unit_log1mexp(2 * beta * ly) - v
  # Observacoes fora de (0, 1) tem densidade zero (log-densidade = -Inf).
  ld <- ifelse(ok, ld, -Inf)
  # Log-sobrevivencia exata: log S(y) = -v (com 0 para y <= 0 e -Inf para y >= 1).
  ls <- ifelse(y <= 0, 0, ifelse(y >= 1, -Inf, -v))

  # Retorna a lista com log-densidade e log-sobrevivencia.
  list(ld = ld, ls = ls)
}

# ------------------------------------------------------------------------------
# Nucleo interno da quantilica da Unit-Omega: Q(p | mu, shape) para A ou B.
# ------------------------------------------------------------------------------
uo_quantile <- function(p, mu, shape, param = c("A", "B")) {
  p <- unit_argument(p, mu, shape)
  # Valida a reparametrizacao escolhida.
  param <- match.arg(param)
  # Constante log(2) da mediana.
  L <- log(2)
  # Recupera (beta, log(alpha)) conforme A ou B.
  if (identical(param, "A")) {
    beta <- shape
    log_alpha <- log(L) - unit_logH(beta * log(mu))
  } else {
    beta <- shape / (-log(mu))
    log_alpha <- unit_logalpha_B(shape)
  }

  # Identifica probabilidades estritamente em (0, 1).
  ok <- is.finite(p) & (p > 0) & (p < 1)
  # Substitui fronteiras por 0.5 temporariamente para calcular sem warnings.
  p_safe <- ifelse(ok, p, 0.5)
  # Calcula u = log(-log(1 - p)) - log(2) - log(alpha).
  u <- log(-log1p(-p_safe)) - log(2) - log_alpha
  # Calcula z = log(tanh(exp(u))) de forma numericamente estavel.
  z <- unit_log_tanh_exp(u)
  # Aplica a transformacao final y = exp(z / beta).
  val <- unit_interior(exp(z / beta))
  # Trata fronteiras exatas: Q(0) = 0, Q(1) = 1, fora de [0, 1] = NA.
  ifelse(p < 0 | p > 1, NA_real_, ifelse(p == 0, 0, ifelse(p == 1, 1, val)))
}

# ------------------------------------------------------------------------------
# Familia exportada 1: UO_A(mu_link = "logit")
# Distribuicao Unit-Omega em (0, 1) — Reparametrizacao A:
#   - mu   in (0, 1): mediana condicional (link padrao "logit")
#   - beta > 0      : parametro de forma constante no tempo (link "log")
# ------------------------------------------------------------------------------
UO_A <- function(mu_link = "logit") {
  # Densidade (ou log-densidade se log = TRUE).
  d_uoa <- function(x, mu = 0.5, beta = 2, log = FALSE) {
    ld <- uo_log_dens_surv(x, mu = mu, shape = beta, param = "A")$ld
    if (log) ld else exp(ld)
  }
  # Acumulada: F(q) = 1 - S(q) = -expm1(log S(q)).
  p_uoa <- function(q, mu = 0.5, beta = 2) {
    -expm1(uo_log_dens_surv(q, mu = mu, shape = beta, param = "A")$ls)
  }
  # Funcao quantilica (habilita garma_centiles()).
  q_uoa <- function(u, mu = 0.5, beta = 2) {
    uo_quantile(u, mu = mu, shape = beta, param = "A")
  }
  # Gerador aleatorio pelo metodo da inversao.
  r_uoa <- function(n, mu = 0.5, beta = 2) {
    # O tamanho do sorteio e definido por n, inclusive com parametros vetoriais.
    u <- stats::runif(n)
    q_uoa(u, mu = rep_len(mu, length(u)), beta = rep_len(beta, length(u)))
  }

  # Registra a familia no garmaflex via garma_family().
  garma_family(
    name        = "UO_A",
    type        = "Continuous",
    d           = d_uoa,
    p           = p_uoa,
    r           = r_uoa,
    q           = q_uoa,
    mu_link     = mu_link,
    extra_links = list(beta = "log"),
    mu_valid    = unit_valid,
    y_valid     = unit_valid,
    defaults    = list(mu = 0.5, beta = 2),
    median      = function(mu) mu
  )
}

# ------------------------------------------------------------------------------
# Familia exportada 2: UO_B(mu_link = "logit")
# Distribuicao Unit-Omega em (0, 1) — Reparametrizacao B:
#   - mu     in (0, 1): mediana condicional (link padrao "logit")
#   - lambda > 0      : parametro de forma constante no tempo (link "log"),
#                       com alpha(lambda) desacoplado de mu e beta = lambda / (-log mu).
# ------------------------------------------------------------------------------
UO_B <- function(mu_link = "logit") {
  # Densidade (ou log-densidade se log = TRUE).
  d_uob <- function(x, mu = 0.5, lambda = 1.5, log = FALSE) {
    ld <- uo_log_dens_surv(x, mu = mu, shape = lambda, param = "B")$ld
    if (log) ld else exp(ld)
  }
  # Acumulada: F(q) = 1 - S(q) = -expm1(log S(q)).
  p_uob <- function(q, mu = 0.5, lambda = 1.5) {
    -expm1(uo_log_dens_surv(q, mu = mu, shape = lambda, param = "B")$ls)
  }
  # Funcao quantilica (habilita garma_centiles()).
  q_uob <- function(u, mu = 0.5, lambda = 1.5) {
    uo_quantile(u, mu = mu, shape = lambda, param = "B")
  }
  # Gerador aleatorio pelo metodo da inversao.
  r_uob <- function(n, mu = 0.5, lambda = 1.5) {
    # O tamanho do sorteio e definido por n, inclusive com parametros vetoriais.
    u <- stats::runif(n)
    q_uob(u, mu = rep_len(mu, length(u)), lambda = rep_len(lambda, length(u)))
  }

  # Registra a familia no garmaflex via garma_family().
  garma_family(
    name        = "UO_B",
    type        = "Continuous",
    d           = d_uob,
    p           = p_uob,
    r           = r_uob,
    q           = q_uob,
    mu_link     = mu_link,
    extra_links = list(lambda = "log"),
    mu_valid    = unit_valid,
    y_valid     = unit_valid,
    defaults    = list(mu = 0.5, lambda = 1.5),
    median      = function(mu) mu
  )
}

# ------------------------------------------------------------------------------
# Funcao de conveniencia exportada: UO(param = c("A", "B"), mu_link = "logit")
# Permite selecionar rapidamente entre UO_A() e UO_B().
# ------------------------------------------------------------------------------
UO <- function(param = c("A", "B"), mu_link = "logit") {
  param <- match.arg(param)
  if (identical(param, "A")) UO_A(mu_link = mu_link) else UO_B(mu_link = mu_link)
}

# ------------------------------------------------------------------------------
# Familia exportada 3: UW_Q(mu_link = "logit", tau = 0.5)
# Distribuicao Unit-Weibull em (0, 1) parametrizada pelo tau-esimo quantil mu
# (padrao tau = 0.5: mediana condicional) e parametro de forma s > 0:
#   F(y | mu, s) = exp(-A * (-log y)^s),  com A = -log(tau) / (-log mu)^s.
# ------------------------------------------------------------------------------
UW_Q <- function(mu_link = "logit", tau = 0.5) {
  # Valida que tau esta estritamente em (0, 1).
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) {
    stop("tau deve ser um numero unico estritamente entre 0 e 1.")
  }
  # Constante positiva L = -log(tau) (igual a log(2) na mediana tau = 0.5).
  L <- -log(tau)

  # Densidade (ou log-densidade se log = TRUE).
  d_uw <- function(x, mu = 0.5, s = 2, log = FALSE) {
    x <- unit_argument(x, mu, s)
    ok <- is.finite(x) & (x > 0) & (x < 1)
    y_safe <- ifelse(ok, x, 0.5)
    ly <- log(y_safe)
    lm <- log(mu)
    # log(A) = log(-log(tau)) - s * log(-log(mu)).
    logA <- log(L) - s * log(-lm)
    # v(y) = A * (-log y)^s.
    v <- exp(logA + s * log(-ly))
    # Log-densidade exata.
    ld <- logA + log(s) - ly + (s - 1) * log(-ly) - v
    ld <- ifelse(ok, ld, -Inf)
    if (log) ld else exp(ld)
  }

  # Acumulada: F(q) = exp(-v(q)).
  p_uw <- function(q, mu = 0.5, s = 2) {
    q <- unit_argument(q, mu, s)
    ok <- is.finite(q) & (q > 0) & (q < 1)
    q_safe <- ifelse(ok, q, 0.5)
    logA <- log(L) - s * log(-log(mu))
    v <- exp(logA + s * log(-log(q_safe)))
    # F(q) = exp(-v); garante 0 em q <= 0 e 1 em q >= 1.
    ifelse(q <= 0, 0, ifelse(q >= 1, 1, exp(-v)))
  }

  # Quantilica: Q(u) = exp(log(mu) * (-log(u) / L)^(1 / s)).
  q_uw <- function(u, mu = 0.5, s = 2) {
    u <- unit_argument(u, mu, s)
    ok <- is.finite(u) & (u > 0) & (u < 1)
    u_safe <- ifelse(ok, u, 0.5)
    val <- unit_interior(exp(log(mu) * (-log(u_safe) / L)^(1 / s)))
    ifelse(u < 0 | u > 1, NA_real_, ifelse(u == 0, 0, ifelse(u == 1, 1, val)))
  }

  # Gerador aleatorio pelo metodo da inversao.
  r_uw <- function(n, mu = 0.5, s = 2) {
    # O tamanho do sorteio e definido por n, inclusive com parametros vetoriais.
    u <- stats::runif(n)
    q_uw(u, mu = rep_len(mu, length(u)), s = rep_len(s, length(u)))
  }

  # Registra a familia no garmaflex via garma_family().
  garma_family(
    name        = if (tau == 0.5) "UW_Q" else paste0("UW_Q", round(100 * tau)),
    type        = "Continuous",
    d           = d_uw,
    p           = p_uw,
    r           = r_uw,
    q           = q_uw,
    mu_link     = mu_link,
    extra_links = list(s = "log"),
    mu_valid    = unit_valid,
    y_valid     = unit_valid,
    defaults    = list(mu = 0.5, s = 2),
    median      = if (tau == 0.5) function(mu) mu else NULL
  )
}
