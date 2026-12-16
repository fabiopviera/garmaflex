# ==============================================================================
# ARQUIVO: R/residuals.R
# OBJETIVO: Calcular residuos para objetos da classe "garmaflex":
#   - type = "quantile" (padrao): residuos quantilicos aleatorizados de
#     Dunn & Smyth (1996), r_t = Phi^{-1}(u_t), que seguem aproximadamente
#     N(0, 1) sob o modelo correto (continuas, discretas e mistas);
#   - type = "cox-snell": residuos de Cox-Snell (aleatorizados para familias
#     discretas/mistas), r_t^{CS} = -log(1 - u_t), que seguem aproximadamente
#     Exponencial(1) sob o modelo correto;
#   - type = "response": residuos brutos na escala da resposta (y_t - mu_t);
#   - type = "link"    : residuos na escala do preditor linear (z_t - eta_t).
# ==============================================================================

# ------------------------------------------------------------------------------
# Funcao auxiliar: isola temporariamente a semente aleatoria global quando o
# usuario informa 'seed' (garante reprodutibilidade sem afetar codigo externo).
# ------------------------------------------------------------------------------
with_local_seed <- function(seed, expr) {
  # Se nenhuma semente foi fornecida, avalia a expressao normalmente.
  if (is.null(seed)) {
    # Executa diretamente no ambiente chamador.
    return(force(expr))
  }
  # Verifica se ja existe uma semente ativa no ambiente global do R.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  # Se existir, salva uma copia para restaurar ao final.
  if (had_seed) {
    # Guarda o vetor interno .Random.seed.
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  # Garante a restauracao automatica mesmo em caso de erro.
  on.exit({
    if (had_seed) {
      # Devolve exatamente a semente que estava ativa antes.
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      # Remove a semente criada caso nao houvesse nenhuma antes.
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  # Aplica a semente solicitada para o calculo atual.
  set.seed(seed)
  # Avalia e retorna o resultado da expressao.
  force(expr)
}

# ------------------------------------------------------------------------------
# Metodo S3 residuals(): calcula residuos do modelo GARMA ajustado.
# Observacao: os primeiros 'condition' instantes sempre retornam NA, mantendo
# alinhamento exato com fitted(object) e com o comprimento da serie original.
# ------------------------------------------------------------------------------
residuals.garmaflex <- function(object,
                                type = c("quantile", "cox-snell", "response", "link"),
                                seed = NULL,
                                ...) {
  # Valida o tipo de residuo solicitado pelo usuario.
  type <- match.arg(type)
  # Recupera o tamanho total da serie e os indices efetivos 'keep'.
  n <- length(object$response)
  ix <- object$keep
  # Inicializa o vetor de saida com NA (posicoes 1:condition permanecem NA).
  out <- rep(NA_real_, n)

  # Caso 1: residuo na escala da resposta (y_t - mu_t).
  if (identical(type, "response")) {
    # Subtrai a media/parametro condicional ajustado da observacao real.
    out[ix] <- object$response[ix] - object$state$mu[ix]
    # Retorna o vetor de residuos brutos.
    return(out)
  }

  # Caso 2: residuo na escala do preditor linear (z_t - eta_t).
  if (identical(type, "link")) {
    # Corresponde exatamente a inovacao e_t usada quando ma_scale = "predictor".
    out[ix] <- object$z[ix] - object$state$eta[ix]
    # Retorna o vetor de residuos na escala do link.
    return(out)
  }

  # Caso 3: residuos baseados na transformacao integral de probabilidade (PIT):
  #         - "quantile" : r_t = Phi^{-1}(u_t) ~ N(0, 1)
  #         - "cox-snell": r_t = -log(1 - u_t) ~ Exp(1)
  # Recupera a familia resolvida e as observacoes efetivas y[keep].
  family <- object$family
  y <- object$response[ix]
  # Monta a lista de parametros condicionais no trecho efetivo (mu + extras).
  args <- c(list(mu = object$state$mu[ix]), object$state$extra)

  # Avalia o limite superior da acumulada: F(y_t | F_{t-1}) = P(Y_t <= y_t).
  upper <- do.call(family$p, c(list(y), args))

  # Avalia o limite estrito a esquerda: F(y_t^- | F_{t-1}) = P(Y_t < y_t).
  # Em R/family.R (Bloco 1), p_left ja e resolvido automaticamente para
  # distribuicoes continuas, discretas (sem erro em y = 0) e mistas nativas.
  if (is.function(family$p_left)) {
    # Chama diretamente a funcao segura p_left da familia.
    lower <- do.call(family$p_left, c(list(y), args))
  } else if (isTRUE(family$discrete)) {
    # Fallback defensivo para objetos antigos: P(Y < y) = max(0, P(Y <= y) - P(Y = y)).
    mass <- do.call(family$d, c(list(y), args, list(log = FALSE)))
    lower <- pmax(0, upper - mass)
  } else if (identical(family$type, "Continuous")) {
    # Em distribuicoes continuas, o limite a esquerda coincide com a acumulada.
    lower <- upper
  } else {
    # Para familias mistas proprias sem p_left, orienta o usuario explicitamente.
    stop("Para familias mistas proprias, forneca 'p_left' em garma_family() ou distribution$p_left.")
  }

  # Verifica integridade numerica dos limites [lower, upper] dentro de [0, 1].
  tol <- 1e-10
  invalid_bounds <- length(lower) != length(y) ||
    length(upper) != length(y) ||
    any(!is.finite(lower) | !is.finite(upper) |
          lower < -tol | upper > 1 + tol | lower > upper + tol)
  # Se houver qualquer violacao matematica, interrompe com diagnostico claro.
  if (invalid_bounds) {
    # Evita produzir residuos silenciosamente corrompidos.
    stop("Limites invalidos da distribuicao acumulada ao calcular os residuos.")
  }

  # Aplica recorte fino para absorver eventuais erros de arredondamento de 1e-12.
  lower <- pmin(pmax(lower, 0), 1)
  upper <- pmax(lower, pmin(upper, 1))

  # Se houver saltos de probabilidade (familias discretas ou atomos de mistas),
  # sorteia u_t ~ Uniforme(lower_t, upper_t) respeitando a semente opcional.
  u <- if (any(lower < upper)) {
    # Usa with_local_seed() para tornar a aleatorizacao reprodutivel quando seed != NULL.
    with_local_seed(seed, stats::runif(length(ix), min = lower, max = upper))
  } else {
    # Para familias continuas, lower == upper e nao ha necessidade de sorteio.
    upper
  }

  # Protege as extremidades 0 e 1 antes das transformacoes para evitar +/-Inf.
  eps <- .Machine$double.eps
  u_safe <- pmin(pmax(u, eps), 1 - eps)

  # Aplica a transformacao correspondente ao tipo de residuo solicitado.
  if (identical(type, "cox-snell")) {
    # Residuo de Cox-Snell: r_t^{CS} = -log(1 - u_t), usando log1p para precisao numerica.
    out[ix] <- -log1p(-u_safe)
  } else {
    # Residuo quantilico aleatorizado: r_t = Phi^{-1}(u_t).
    out[ix] <- stats::qnorm(u_safe)
  }
  # Retorna o vetor de residuos de comprimento n.
  out
}
