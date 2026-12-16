# ==============================================================================
# ARQUIVO: R/dls.R
# OBJETIVO: Construir familias log-simetricas discretas (DLS) para modelos
#           GARMA de contagem a partir de uma variavel latente positiva
#           X = mu * exp(sigma * Z) e discretizacao Y = floor(X), com seis
#           geradores simetricos Z: normal, t, normal contaminada,
#           exponencial-potencia, Birnbaum-Saunders (normal) e Birnbaum-Saunders-t.
# ==============================================================================

# ------------------------------------------------------------------------------
# Funcao exportada: DLS()
# Retorna um objeto de familia compativel com garma_fit(), expondo funcoes de
# massa (d), acumulada (p), limite a esquerda (p_left), geracao aleatoria (r),
# mediana condicional (garma_median) e condicao de finitude da media.
# ------------------------------------------------------------------------------
DLS <- function(kernel = c("normal", "t", "contaminated", "power", "bs", "bst"),
                df = 4,
                omega = 0.5,
                delta = 0.5,
                xi = -0.5,
                gamma = 0.5,
                estimate = NULL) {
  # Valida o gerador simetrico escolhido pelo usuario.
  kernel <- match.arg(kernel)
  # Funcao auxiliar: verifica se o valor e um escalar numerico finito.
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)

  # Valida os dominios dos parametros de forma conforme o gerador escolhido.
  if (kernel %in% c("t", "bst") && (!scalar(df) || df <= 0)) {
    stop("df deve ser um numero positivo.")
  }
  if (identical(kernel, "contaminated") &&
      (!scalar(omega) || omega <= 0 || omega >= 1 ||
       !scalar(delta) || delta <= 0 || delta >= 1)) {
    stop("omega e delta devem estar estritamente em (0, 1).")
  }
  if (identical(kernel, "power") && (!scalar(xi) || xi <= -1 || xi > 1)) {
    stop("xi deve estar no intervalo (-1, 1].")
  }
  if (kernel %in% c("bs", "bst") && (!scalar(gamma) || gamma <= 0)) {
    stop("gamma deve ser um numero positivo.")
  }

  # Lista os parametros de forma disponiveis para o gerador selecionado.
  available <- switch(
    kernel,
    normal       = character(),
    t            = "df",
    contaminated = c("omega", "delta"),
    power        = "xi",
    bs           = "gamma",
    bst          = c("gamma", "df")
  )

  # Quando estimate = NULL, estima todos os parametros de forma exceto 'df'.
  if (is.null(estimate)) {
    estimate <- setdiff(available, "df")
  }
  # Valida que 'estimate' contem nomes distintos pertencentes ao gerador atual.
  if (!is.character(estimate) || anyNA(estimate) || anyDuplicated(estimate) ||
      !all(estimate %in% available)) {
    stop("estimate deve nomear parametros de forma distintos do gerador selecionado.")
  }
  # O parametro 'xi' estimado e mapeado para o interior (-1, 1); xi = 1 so e valido fixo.
  if ("xi" %in% estimate && xi == 1) {
    stop("Use um valor inicial xi < 1 quando 'xi' for estimado.")
  }
  # Mantem a ordem canonica definida em 'available'.
  estimate <- intersect(available, estimate)
  # Guarda os valores padrao/iniciais de todos os parametros de forma.
  defaults <- list(df = df, omega = omega, delta = delta, xi = xi, gamma = gamma)

  # Log-sobrevivencia log P(Z > z) para argumento padronizado z >= 0.
  tail_log <- switch(
    kernel,
    normal = function(z, df, omega, delta, xi, gamma) {
      stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
    },
    t = function(z, df, omega, delta, xi, gamma) {
      stats::pt(z, df, lower.tail = FALSE, log.p = TRUE)
    },
    contaminated = function(z, df, omega, delta, xi, gamma) {
      # Combina as duas caudas normais na escala log usando log-sum-exp estavel.
      a <- log1p(-omega) + stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
      b <- log(omega) + stats::pnorm(sqrt(delta) * z, lower.tail = FALSE, log.p = TRUE)
      m <- pmax(a, b)
      m + log1p(exp(pmin(a, b) - ifelse(is.finite(m), m, 0)))
    },
    power = function(z, df, omega, delta, xi, gamma) {
      # Usa a representacao gama da cauda da exponencial-potencia.
      r <- 2 / (1 + xi)
      log(0.5) + stats::pgamma(z^r / 2, shape = 1 / r, lower.tail = FALSE, log.p = TRUE)
    },
    bs = function(z, df, omega, delta, xi, gamma) {
      stats::pnorm((2 / gamma) * sinh(z / 2), lower.tail = FALSE, log.p = TRUE)
    },
    bst = function(z, df, omega, delta, xi, gamma) {
      stats::pt((2 / gamma) * sinh(z / 2), df, lower.tail = FALSE, log.p = TRUE)
    }
  )

  # Gerador aleatorio para a variavel simetrica padronizada Z.
  draw_z <- switch(
    kernel,
    normal = function(n, df, omega, delta, xi, gamma) {
      stats::rnorm(n)
    },
    t = function(n, df, omega, delta, xi, gamma) {
      stats::rt(n, df)
    },
    contaminated = function(n, df, omega, delta, xi, gamma) {
      # Infla o desvio-padrao por 1/sqrt(delta) com probabilidade omega.
      stats::rnorm(n) * ifelse(stats::runif(n) < omega, 1 / sqrt(delta), 1)
    },
    power = function(n, df, omega, delta, xi, gamma) {
      # Simula magnitude via gama e sinal aleatorio +/- 1.
      r <- 2 / (1 + xi)
      sample(c(-1, 1), n, replace = TRUE) * (2 * stats::rgamma(n, shape = 1 / r))^(1 / r)
    },
    bs = function(n, df, omega, delta, xi, gamma) {
      2 * asinh(gamma * stats::rnorm(n) / 2)
    },
    bst = function(n, df, omega, delta, xi, gamma) {
      2 * asinh(gamma * stats::rt(n, df) / 2)
    }
  )

  # Avalia log P(Z > z) se upper = TRUE ou log P(Z <= z) se upper = FALSE,
  # explorando a simetria de Z em torno de zero para evitar perda de precisao.
  log_prob <- function(z, upper, ...) {
    lt <- tail_log(abs(z), ...)
    ifelse((z >= 0) == upper, lt, log(-expm1(lt)))
  }

  # Funcao de massa de probabilidade: P(Y = y) = F_X(y + 1) - F_X(y),
  # calculada na mesma cauda em escala log para evitar cancelamento catastrofico.
  d <- function(x, mu = 1, sigma = 0.3, log = FALSE, df, omega, delta, xi, gamma) {
    # Suporte valido: inteiros nao negativos finitos.
    ok <- is.finite(x) & x >= 0 & x == floor(x)
    y <- pmax(0, ifelse(ok, x, 0))
    # Extremidades padronizadas na escala log-latente.
    a <- (base::log(y) - base::log(mu)) / sigma
    b <- (base::log(y + 1) - base::log(mu)) / sigma
    # Escolhe a cauda superior quando a >= 0 e a inferior quando a < 0.
    upper <- a >= 0
    large <- log_prob(ifelse(upper, a, b), upper, df, omega, delta, xi, gamma)
    small <- log_prob(ifelse(upper, b, a), upper, df, omega, delta, xi, gamma)
    # Calcula log(exp(large) - exp(small)) de forma numericamente estavel.
    lp <- large + base::log(-expm1(ifelse(is.infinite(large), 0, pmin(0, small - large))))
    # Valores fora do suporte recebem log-probabilidade -Inf (massa 0).
    lp <- ifelse(ok, lp, -Inf)
    if (log) lp else exp(lp)
  }

  # Funcao de distribuicao acumulada: P(Y <= q) = F_X(floor(q) + 1).
  p <- function(q, mu = 1, sigma = 0.3, lower.tail = TRUE, log.p = FALSE,
                df, omega, delta, xi, gamma) {
    z <- (log(pmax(floor(q) + 1, 0)) - log(mu)) / sigma
    lp <- log_prob(z, !lower.tail, df, omega, delta, xi, gamma)
    if (log.p) lp else exp(lp)
  }

  # Limite estrito a esquerda: P(Y < q) = P(Y <= floor(q) - 1) para inteiros q >= 1,
  # e exatamente 0 quando q <= 0 (evita qualquer erro em residuos no zero).
  p_left <- function(q, mu = 1, sigma = 0.3, df, omega, delta, xi, gamma) {
    # Calcula F(q - 1) apenas onde q > 0; retorna 0 em q <= 0.
    res <- numeric(length(q))
    pos <- is.finite(q) & q > 0
    if (any(pos)) {
      # Para inteiros y >= 1, P(Y < y) = P(Y <= y - 1); para nao inteiros, P(Y <= floor(q)).
      q_prev <- ifelse(q[pos] == floor(q[pos]), q[pos] - 1, floor(q[pos]))
      res[pos] <- p(q_prev, mu = mu, sigma = sigma, lower.tail = TRUE, log.p = FALSE,
                    df = df, omega = omega, delta = delta, xi = xi, gamma = gamma)
    }
    res
  }

  # Gerador aleatorio: simula X = mu * exp(sigma * Z) e aplica Y = floor(X).
  r <- function(n, mu = 1, sigma = 0.3, df, omega, delta, xi, gamma) {
    floor(exp(log(mu) + sigma * draw_z(n, df, omega, delta, xi, gamma)))
  }

  # Links e validadores para mu, sigma e parametros de forma opcionais.
  log_link <- stats::make.link("log")
  logit_link <- stats::make.link("logit")
  positive <- function(x) all(is.finite(x) & x > 0)
  fraction <- function(x) all(is.finite(x) & x > 0 & x < 1)

  # Mapa de links especificos de cada parametro de forma.
  links <- list(
    df    = log_link,
    omega = logit_link,
    delta = logit_link,
    xi    = logit_link,
    gamma = log_link
  )
  # Ajusta o link de 'xi' para mapear (-1, 1) <-> (-Inf, +Inf).
  links$xi$linkfun <- function(x) stats::qlogis((x + 1) / 2)
  links$xi$linkinv <- function(x) 2 * stats::plogis(x) - 1

  # Mapa de validadores de dominio para cada parametro de forma.
  valid <- list(
    df    = positive,
    omega = fraction,
    delta = fraction,
    xi    = function(x) all(is.finite(x) & x > -1 & x < 1),
    gamma = positive
  )

  # Fixa os valores padrao dos parametros de forma na assinatura das funcoes d, p, p_left e r,
  # de modo que o otimizador passe apenas os parametros efetivamente estimados.
  bind_shape <- function(fun) {
    args <- formals(fun)
    args[names(defaults)] <- defaults
    formals(fun) <- args
    fun
  }

  # Monta o objeto de familia no padrao reconhecido por resolve_family().
  family <- list(
    family             = c(paste0("DLS_", kernel), "Discrete log-symmetric"),
    type               = "Discrete",
    parameters         = list(mu = TRUE, sigma = TRUE),
    mu.link            = "log",
    sigma.link         = "log",
    mu.linkfun         = log_link$linkfun,
    sigma.linkfun      = log_link$linkfun,
    mu.linkinv         = log_link$linkinv,
    sigma.linkinv      = log_link$linkinv,
    mu.valid           = positive,
    sigma.valid        = positive,
    y.valid            = function(y) all(is.finite(y) & y >= 0 & y == floor(y)),
    garma_distribution = lapply(list(d = d, p = p, p_left = p_left, r = r), bind_shape),
    # Mediana inferior exata da contagem: ceiling(mu) - 1.
    garma_median       = function(mu) ceiling(mu) - 1,
    # Condicao teorica para existencia de media condicional finita.
    garma_mean_finite  = function(sigma, df = defaults$df, xi = defaults$xi) {
      switch(
        kernel,
        t     = FALSE,
        bst   = sigma < df / 2,
        power = xi < 1 || sigma < 0.5,
        TRUE
      )
    }
  )

  # Registra os parametros de forma que foram selecionados para estimacao conjunta.
  for (nm in estimate) {
    family$parameters[[nm]] <- TRUE
    family[[paste0(nm, ".linkfun")]] <- links[[nm]]$linkfun
    family[[paste0(nm, ".linkinv")]] <- links[[nm]]$linkinv
    family[[paste0(nm, ".valid")]] <- valid[[nm]]
  }

  # Retorna o objeto com hierarquia S3 compativel com gamlss.family.
  structure(family, class = c("garma_dls_family", "gamlss.family", "family"))
}
