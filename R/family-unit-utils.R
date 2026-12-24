# R/family-unit-utils.R: calculo numerico das familias em (0, 1).

# O suporte de mu e de y e aberto, mesmo com um link personalizado.
unit_valid <- function(x) all(is.finite(x) & x > 0 & x < 1)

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
# Funcao auxiliar 5: log de H(exp(-w), 1), recebendo log(w).
# H(exp(-w),1) = log((1+exp(-w))/(1-exp(-w))) = 2*atanh(exp(-w)).
# Para w muito pequeno, H = log(2)-log(w) + O(w^2), sem formar w.
# Esta forma evita underflow do argumento quando alpha ou beta sao extremos.
# ------------------------------------------------------------------------------
unit_logH_exp <- function(log_w) {
  # O ramo pequeno preserva a precisao mesmo quando exp(log_w) seria zero.
  out <- log(log(2) - pmin(log_w, -20))
  # Nos demais pontos, usa o nucleo H ja auditado, inclusive para w = Inf.
  regular <- which(log_w > -20)
  out[regular] <- unit_logH(-exp(log_w[regular]))
  out
}

# Coordenada computacional de B: lambda = -log(tanh(log(2)/(2*alpha))).
# Identidade: lambda = H(exp(-log(2)/alpha), 1).
# Retorna log(lambda) sem formar exp(-log(2)/alpha) nem lambda.
uo_B_loglambda <- function(alpha) {
  unit_logH_exp(log(log(2)) - log(alpha))
}

# Nucleo de B com alpha fixo. Escreve h = (-log(y))/(-log(mu))
# e w = lambda*h = -beta*log(y), evitando formar beta em caudas extremas.
uo_B_components <- function(y, mu, alpha) {
  ly <- log(y)
  log_alpha <- log(alpha)
  log_h <- log(-ly) - log(-log(mu))
  log_w <- uo_B_loglambda(alpha) + log_h
  # Risco V = alpha*H(exp(-w),1); a acumulada usa log(V).
  log_v <- log_alpha + unit_logH_exp(log_w)
  # Se t = log(2)/alpha e grande e w e pequeno, H ~ log(2)-log(w).
  # Como log(lambda) ~ log(2)-t, V ~ log(2)-alpha*log(h).
  # A expressao evita inclusive Inf*0 para alpha subnormal.
  small_w <- which(log_w <= -20 & log(log(2)) - log_alpha > log(30))
  log_v[small_w] <- log(log(2) - alpha[small_w] * log_h[small_w])
  # Densidade: f = alpha * beta/[y*sinh(w)] * exp(-V).
  # Reescreve beta = w/(-log(y)), isolando w/sinh(w) -> 1 quando w -> 0.
  log_ratio <- numeric(length(y))
  regular <- which(log_w > -20)
  if (length(regular)) {
    # log(w/sinh(w)) = log(2)+log(w)-w-log(1-exp(-2*w)).
    w <- exp(log_w[regular])
    log_ratio[regular] <- log(2) + log_w[regular] - w - unit_log1mexp(-2*w)
  }
  # Se w transborda, a razao tende a zero.
  log_ratio[which(log_w == Inf)] <- -Inf
  ld <- log_alpha - ly - log(-ly) + log_ratio - exp(log_v)
  list(ld = ld, log_v = log_v)
}

# Inversao de B: log(y) = log(mu)*H(exp(-V/alpha),1)/lambda.
# Trabalha com o log da razao de H para evitar underflow simultaneo.
uo_B_log_inverse <- function(log_v, mu, alpha) {
  log_c <- log(log(2))
  log_alpha <- log(alpha)
  log_t <- log_c - log_alpha
  log_t_v <- log_v - log_alpha
  log_ratio <- unit_logH_exp(log_t_v) - uo_B_loglambda(alpha)
  # Quando ambos os argumentos sao grandes, H(exp(-t)) ~ 2*exp(-t).
  # log da razao = (log(2)-V)/alpha; expm1 evita cancelamento na mediana.
  large <- which(log_t > log(30) & log_t_v > log(30))
  log_ratio[large] <- -log(2) * expm1(log_v[large] - log_c) / alpha[large]
  # V=log(2) identifica a mediana, inclusive nos limites numericos.
  log_ratio[which(log_v == log_c)] <- 0
  # Usa o log do valor absoluto de log(y), sem multiplicar Inf por zero.
  -exp(log(-log(mu)) + log_ratio)
}

# Verifica argumentos logicos escalares (mesma convencao para d, p e q).
unit_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}

# O nivel quantilico e fixo em cada objeto de familia.
unit_validate_tau <- function(tau) {
  if (!is.numeric(tau) || length(tau) != 1L ||
      !is.finite(tau) || tau <= 0 || tau >= 1) {
    stop("tau must be a single number strictly between 0 and 1.", call. = FALSE)
  }
}

# Recicla argumentos numericos ate o maior comprimento, como no R base.
# A validacao e elemento a elemento: NA/NaN propagam, dominios invalidos
# produzem NaN com aviso, sem contaminar as demais avaliacoes.
unit_eval <- function(x, mu, shape, tau, fun, probability = FALSE, log.p = FALSE) {
  # Os quatro argumentos devem ser numericos (logicos tambem sao aceitos).
  args <- list(x, mu, shape, tau)
  if (!all(vapply(args, function(z) (is.numeric(z) && !is.complex(z)) || is.logical(z), logical(1)))) {
    stop("Distribution arguments must be numeric.", call. = FALSE)
  }
  # Um argumento vazio implica resultado vazio, inclusive quando n = 0.
  sizes <- lengths(args)
  if (any(sizes == 0L)) return(numeric())
  # Expande todos os vetores, nao apenas o argumento de observacao.
  n <- max(sizes)
  args <- lapply(args, rep_len, length.out = n)
  x <- args[[1L]]
  mu <- args[[2L]]
  shape <- args[[3L]]
  tau <- args[[4L]]
  # Distingue NA de NaN e evita operacoes matematicas em ambos.
  missing <- Reduce(`|`, lapply(args, is.na))
  nan <- Reduce(`|`, lapply(args, is.nan))
  plain_na <- Reduce(`|`, lapply(args, function(z) is.na(z) & !is.nan(z)))
  out <- rep(NA_real_, n)
  out[nan & !plain_na] <- NaN
  # Dominios: mu e tau em (0,1), forma finita e positiva.
  valid <- !missing & is.finite(mu) & mu > 0 & mu < 1 &
    is.finite(shape) & shape > 0 & is.finite(tau) & tau > 0 & tau < 1
  # Probabilidades em [0,1] ou log-probabilidades em [-Inf,0].
  if (probability) {
    valid <- valid & if (log.p) x <= 0 else x >= 0 & x <= 1
  }
  # Valores infinitos de x sao permitidos para densidade e acumulada.
  bad <- !missing & !valid
  if (any(bad)) {
    warning("NaNs produced", call. = FALSE)
    out[bad] <- NaN
  }
  # O nucleo recebe apenas elementos validos e vetores alinhados.
  if (any(valid)) {
    out[valid] <- fun(x[valid], mu[valid], shape[valid], tau[valid])
  }
  out
}

# Calcula log(1-exp(-exp(v))) sem perder probabilidades muito pequenas.
# Aqui v e o logaritmo do risco acumulado (ou da CDF negativa em log).
unit_log_complement <- function(v) {
  # Para v muito negativo, log(1-exp(-exp(v))) = v em precisao dupla.
  out <- v
  idx <- !is.na(v) & v >= -36
  out[idx] <- unit_log1mexp(-exp(v[idx]))
  out
}

# Seleciona uma das duas caudas diretamente em log, sem subtrair de 1.
# log_v = log(V); reverse = TRUE identifica a Unit-Weibull, F = exp(-V).
unit_probability <- function(log_v, reverse, lower.tail, log.p) {
  # Para as demais familias, S = exp(-V).
  lp <- if (lower.tail == reverse) -exp(log_v) else unit_log_complement(log_v)
  # Converte para a escala de probabilidade apenas quando solicitado.
  if (log.p) lp else exp(lp)
}
