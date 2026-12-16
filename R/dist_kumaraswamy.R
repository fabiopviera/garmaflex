# ==============================================================================
# ARQUIVO: R/dist_kumaraswamy.R
# OBJETIVO: Exemplo completo e autocontido de uma distribuicao nova (Kumaraswamy
#           quantilica no intervalo (0, 1)) registrada via garma_family(), sem
#           necessidade de programar derivadas analiticas.
#           Use este arquivo como modelo para adicionar novas distribuicoes
#           (Unit Burr XII, Unit Weibull, Simplex quantilica, etc.).
# ==============================================================================

# ------------------------------------------------------------------------------
# Funcao construtora exportada: KUM_Q(mu_link = "logit", tau = 0.5)
#   - mu  in (0, 1): quantil condicional de ordem tau (padrao tau = 0.5: mediana)
#   - phi > 0      : parametro de precisao/forma constante no tempo
#
# Relacao de parametrizacao:
#   psi = log(1 - tau) / log(1 - mu^phi)
#   F(y | mu, phi) = 1 - (1 - y^phi)^psi   =>   F(mu | mu, phi) = tau
# ------------------------------------------------------------------------------
KUM_Q <- function(mu_link = "logit", tau = 0.5) {
  # Valida que o nivel quantilico tau e um escalar estritamente em (0, 1).
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0 || tau >= 1) {
    # Interrompe se tau estiver fora do intervalo aberto (0, 1).
    stop("tau deve ser um numero unico estritamente entre 0 e 1.")
  }

  # Trabalha com log(psi) para evitar que mu^phi arredonde para 0
  # ou 1. unit_logK(v) calcula log(-log(1-exp(v))) nas duas caudas.
  log_psi <- function(mu, phi) {
    log(-log1p(-tau)) - unit_logK(phi * log(mu))
  }

  # 1) Log-densidade a partir do risco acumulado V(y) = -psi*log(1-y^phi).
  # Calcular V em escala log evita o produto indeterminado Inf * 0.
  d_kum <- function(x, mu = 0.5, phi = 2, log = FALSE) {
    x <- unit_argument(x, mu, phi)
    ok <- is.finite(x) & x > 0 & x < 1
    ly <- log(ifelse(ok, x, 0.5))
    lp_psi <- log_psi(mu, phi)
    v <- exp(lp_psi + unit_logK(phi * ly))
    lp <- log(phi) + lp_psi + (phi - 1) * ly - unit_log1mexp(phi * ly) - v
    lp <- ifelse(ok, lp, -Inf)
    if (log) lp else exp(lp)
  }

  # 2) F(q) = 1 - exp(-V(q)). As fronteiras da acumulada sao exatas.
  p_kum <- function(q, mu = 0.5, phi = 2) {
    q <- unit_argument(q, mu, phi)
    qc <- ifelse(q > 0 & q < 1, q, 0.5)
    v <- exp(log_psi(mu, phi) + unit_logK(phi * log(qc)))
    ifelse(q <= 0, 0, ifelse(q >= 1, 1, -expm1(-v)))
  }

  # 3) Q(u) = (1 - exp(-a))^(1/phi), com a = -log(1-u)/psi.
  # Se log(a) < -36, log(1-exp(-a)) coincide com log(a) em precisao
  # dupla. Para a = Inf, unit_log1mexp(-Inf) devolve o limite zero.
  q_kum <- function(u, mu = 0.5, phi = 2) {
    u <- unit_argument(u, mu, phi)
    uc <- ifelse(u > 0 & u < 1, u, 0.5)
    log_a <- log(-log1p(-uc)) - log_psi(mu, phi)
    log_base <- log_a
    mid <- !is.na(log_a) & log_a >= -36
    log_base[mid] <- unit_log1mexp(-exp(log_a[mid]))
    val <- unit_interior(exp(log_base / phi))
    # Corrige o arredondamento apenas no interior, mantendo Q(0) e Q(1).
    ifelse(u < 0 | u > 1, NA_real_, ifelse(u == 0, 0, ifelse(u == 1, 1, val)))
  }

  # 4) Gerador aleatorio pelo metodo da inversao: Y = Q(U | mu, phi).
  r_kum <- function(n, mu = 0.5, phi = 2) {
    # Sorteia n variaveis uniformes em (0, 1) e aplica a funcao quantilica.
    # O tamanho do sorteio e definido por n, inclusive com parametros vetoriais.
    u <- stats::runif(n)
    q_kum(u, mu = rep_len(mu, length(u)), phi = rep_len(phi, length(u)))
  }

  # Registra a nova distribuicao usando garma_family() (de R/custom_family.R).
  garma_family(
    # Nome curto da familia (inclui o quantil percentual quando tau != 0.5).
    name        = if (tau == 0.5) "KUM_Q" else paste0("KUM_Q", round(100 * tau)),
    # Distribuicao continua no intervalo aberto (0, 1).
    type        = "Continuous",
    # Funcoes obrigatorias (d, p, r) e opcional (q) — sem nenhuma derivada.
    d           = d_kum,
    p           = p_kum,
    r           = r_kum,
    q           = q_kum,
    # Ligacao para o quantil condicional mu em (0, 1) (padrao "logit").
    mu_link     = mu_link,
    # Parametro auxiliar phi > 0 otimizado de forma irrestrita na escala log.
    extra_links = list(phi = "log"),
    # Valida que todas as observacoes da resposta y pertencem a (0, 1).
    mu_valid    = unit_valid,
    y_valid     = unit_valid,
    # Chutes iniciais seguros na escala natural quando start = NULL.
    defaults    = list(mu = 0.5, phi = 2),
    # Quando tau = 0.5, mu coincide exatamente com a mediana condicional.
    median      = if (tau == 0.5) function(mu) mu else NULL
  )
}
