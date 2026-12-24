# R/forecast.R: simulacao e previsao.

# ------------------------------------------------------------------------------
# Funcao interna: constroi o preditor linear futuro b_{n+1}, ..., b_{n+h}
# a partir de 'newdata' (quando ha covariaveis) ou de 'h' (quando y ~ 1).
# ------------------------------------------------------------------------------
future_baseline <- function(object, newdata, h) {
  # Se 'h' foi informado, valida que e um inteiro positivo unico.
  if (!is.null(h) && (!is.numeric(h) || length(h) != 1L ||
      !is.finite(h) || h < 1 || h != floor(h))) {
    # Interrompe com mensagem clara sobre o horizonte h.
    stop("h must be a positive integer.")
  }

  # Verifica se o modelo ajustado possui covariaveis alem do intercepto.
  has_covariates <- length(all.vars(object$terms)) > 0L || !is.null(object$additive)

  # Caso 'newdata' nao tenha sido fornecido pelo usuario...
  if (is.null(newdata)) {
    # Se o modelo usa covariaveis, exige 'newdata' explicitamente.
    if (has_covariates) {
      # Orienta o usuario a passar o data.frame com as covariaveis futuras.
      stop("Supply newdata with future covariates. For intercept-only models (y ~ 1), use h.")
    }
    # Para modelos sem covariaveis, assume h = 1 passo se 'h' tambem for NULL.
    if (is.null(h)) {
      # Horizonte padrao de 1 passo a frente.
      h <- 1L
    }
    # Cria um data.frame vazio com exatamente 'h' linhas para gerar o intercepto.
    newdata <- data.frame(row.names = seq_len(as.integer(h)))
  }

  # Se houver splines, reconstrói a base original sem reaprender os nós.
  if (!is.null(object$additive)) {
    # Reutiliza a parametrização centrada do ajuste.
    d <- garma_new_spline_design(object$additive, newdata)
    # Confere o horizonte explicitamente informado.
    if (!is.null(h) && h != nrow(d$X)) stop("h must match nrow(newdata).")
    # Retorna o componente sistemático completo na escala do link.
    return(drop(d$X %*% object$beta) + d$offset)
  }
  # Constroi o model.frame futuro usando os mesmos termos, niveis e contrastes do treino.
  frame <- stats::model.frame(
    object$terms,
    newdata,
    na.action = stats::na.fail,
    xlev      = object$xlevels
  )
  # Gera a matriz de regressao futura X_futuro.
  x <- stats::model.matrix(
    object$terms,
    frame,
    contrasts.arg = object$contrasts
  )
  # Se o usuario informou tanto 'h' quanto 'newdata', exige que ambos concordem.
  if (!is.null(h) && as.integer(h) != nrow(x)) {
    # Evita ambiguidade entre o numero de linhas de newdata e o argumento h.
    stop("h must match nrow(newdata).")
  }
  # Extrai o offset futuro caso a formula original possua termo offset().
  offset <- stats::model.offset(frame)
  # Se nao houver offset na formula, preenche com zeros.
  if (is.null(offset)) {
    # Offset nulo para o horizonte futuro.
    offset <- numeric(nrow(x))
  }
  # Calcula o preditor linear de regressao futuro: b_futuro = X_futuro %*% beta + offset.
  b <- if (length(object$beta) > 0L) {
    # Produto matriz-vetor sem nomes extras, somado ao offset.
    unname(drop(x %*% object$beta) + offset)
  } else {
    # Caso nao haja coeficientes beta, usa apenas o offset.
    offset
  }
  # Garante que todos os valores do preditor futuro sao finitos.
  if (length(b) == 0L || any(!is.finite(b))) {
    # Interrompe se houver covariaveis futuras invalidas ou gerando Inf/NaN.
    stop("Invalid future covariates or non-finite predictor.")
  }
  # Retorna o vetor de preditores lineares futuros de comprimento h.
  b
}

# ------------------------------------------------------------------------------
# Metodo S3 simulate(): simula 'nsim' trajetorias futuras de comprimento h
# condicionadas nas ultimas m = max(ar_lags, ma_lags) observacoes do treino,
# preservando o estado do gerador aleatorio global quando 'seed' e informado.
# ------------------------------------------------------------------------------
simulate.garmaflex <- function(object,
                               nsim = 1L,
                               seed = NULL,
                               newdata = NULL,
                               h = NULL,
                               ...) {
  # Valida que 'nsim' e um inteiro positivo unico.
  if (!is.numeric(nsim) || length(nsim) != 1L ||
      !is.finite(nsim) || nsim < 1 || nsim != floor(nsim)) {
    # Interrompe se nsim nao for um inteiro >= 1.
    stop("nsim must be a positive integer.")
  }
  # Converte nsim explicitamente para inteiro.
  nsim <- as.integer(nsim)

  # Se uma semente 'seed' foi fornecida, isola seu efeito para nao alterar
  # o estado aleatorio global do usuario apos o termino da funcao.
  if (!is.null(seed)) {
    # Verifica se ja existia uma semente ativa no ambiente global.
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    # Se existia, salva uma copia dela antes de chamar set.seed().
    if (had_seed) {
      # Guarda a semente original.
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
    }
    # Garante a restauracao automatica da semente original ao sair da funcao.
    on.exit({
      if (had_seed) {
        # Restaura exatamente o estado aleatorio anterior.
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        # Remove a semente criada caso nao existisse nenhuma antes.
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    # Define a semente solicitada para esta simulacao.
    set.seed(seed)
  }

  # O sorteio ocorre apenas aqui. O plug-in nao depende da semente.
  forecast_paths(object, newdata, h, mode = "simulation", nsim = nsim)
}

# Prepara o historico uma unica vez, com a mesma origem para os dois metodos.
# No plug-in basta uma passagem deterministica pela recursao.
forecast_paths <- function(object, newdata, h, mode, nsim = 1L) {
  # Calcula o preditor linear futuro b_{n+1}, ..., b_{n+h}.
  future <- future_baseline(object, newdata, h)
  # Horizonte efetivo de previsao.
  horizon <- length(future)

  # Determina a janela historica minima m = max(ar_lags, ma_lags) necessaria
  # para alimentar as defasagens dos primeiros passos futuros.
  m <- max(c(0L, object$ar_lags, object$ma_lags))
  # Seleciona os indices das ultimas m observacoes do periodo de treino.
  history <- utils::tail(seq_along(object$response), m)

  # O mesmo historico inicializa as trajetorias e a previsao plug-in.
  past <- garma_history(object)

  # Concatena os ultimos m valores historicos com os h passos futuros:
  # - Preditor de regressao b
  b_full <- c(object$state$b[history], future)
  # - Preditor linear filtrado eta
  eta_full <- c(past$eta[history], future)
  # - Parametro condicional mu (usada quando ma_scale == "response")
  mu_full <- c(past$mu[history], rep(NA_real_, horizon))
  # - Serie na escala da resposta y (usada quando ma_scale == "response")
  y_full <- c(object$response[history], rep(NA_real_, horizon))
  # - Serie transformada z = g(y*)
  z_full <- c(object$z[history], rep(NA_real_, horizon))

  # Apenas a simulacao requer uma matriz de trajetorias.
  steps <- seq_len(horizon)
  if (mode == "simulation") {
    draws <- matrix(NA_real_, nrow = horizon, ncol = nsim)
  }

  for (i in seq_len(nsim)) {
    path <- walk_garma(
      b        = b_full,
      z        = z_full,
      y        = y_full,
      ar       = object$ar,
      ma       = object$ma,
      ar_lags  = object$ar_lags,
      ma_lags  = object$ma_lags,
      first    = m + 1L,
      family   = object$family,
      extra    = object$state$extra,
      ma_init  = past$ma_init,
      ma_scale = past$ma_scale,
      ar_type  = past$ar_type,
      mode     = mode,
      eta_init = eta_full,
      mu_init  = mu_full
    )
    # O parametro mu pode ser a mediana ou outro quantil. Mantemos seu
    # nome e a escala do preditor para permitir a conferencia da recursao.
    if (mode == "plugin") {
      if (is.null(path)) {
        stop("Invalid plug-in forecast. Check the states and domain of mu.")
      }
      return(data.frame(h = steps, mu = path$mu[m + steps], eta = path$eta[m + steps]))
    }
    # Se a simulacao divergiu ou gerou observacao fora do suporte, interrompe com diagnostico.
    if (is.null(path)) {
      # Orienta o usuario a verificar estabilidade e covariaveis futuras.
      stop("Path ", i, " was invalid during simulation. ",
           "Check model stability, future covariates and lag_transform.")
    }
    # Extrai apenas os 'horizon' valores futuros simulados (descartando os m historicos).
    draws[, i] <- path$y[m + steps]
  }

  # Retorna a matriz h x nsim com todas as realizacoes futuras simuladas.
  draws
}

# ------------------------------------------------------------------------------
# Metodo S3 predict(): escolhe a recursao plug-in ou resume as trajetorias
# simuladas. O padrao continua sendo a simulacao para chamadas sem method.
# ------------------------------------------------------------------------------
predict.garmaflex <- function(object,
                              newdata = NULL,
                              h = NULL,
                              nsim = 2000L,
                              level = 0.95,
                              seed = NULL,
                              ...,
                              point = c("auto", "mean", "median"),
                              method = c("simulation", "plugin")) {
  # Aceita tambem a grafia do generico simulate(). Um metodo desconhecido
  # deve falhar explicitamente, em vez de cair na simulacao.
  if (identical(method, "simulate")) method <- "simulation"
  method <- match.arg(method)
  if (method == "plugin") {
    return(forecast_paths(object, newdata, h, mode = method))
  }

  # Os demais argumentos dizem respeito apenas a distribuicao simulada.
  # Valida o nivel de confianca/credibilidade do intervalo preditivo em (0, 1).
  if (!is.numeric(level) || length(level) != 1L ||
      !is.finite(level) || level <= 0 || level >= 1) {
    # Interrompe se 'level' estiver fora do intervalo aberto (0, 1).
    stop("level must be a number strictly between 0 and 1.")
  }
  # Valida o tipo de previsao pontual solicitado ("auto", "mean" ou "median").
  point <- match.arg(point)

  # Se point == "auto", escolhe "median" para familias que definem mediana
  # (como DLS e KUM_Q(tau = 0.5)) e "mean" para as demais.
  if (identical(point, "auto")) {
    # Usa a mediana quando a familia parametriza ou expoe mediana diretamente.
    point <- if (is.function(object$family$median)) "median" else "mean"
  }

  # Verifica se a familia possui condicao de finitude da media (ex.: DLS("t") com df <= 1).
  finite_mean <- object$family$mean_finite
  # Se o usuario pediu point = "mean" mas a media teorica e infinita, interrompe.
  if (identical(point, "mean") && is.function(finite_mean)) {
    # Seleciona os parametros auxiliares aceitos pela funcao mean_finite.
    mf_args <- object$state$extra[intersect(names(object$state$extra), names(formals(finite_mean)))]
    # Avalia se a media condicional e finita nos parametros estimados.
    if (!isTRUE(do.call(finite_mean, mf_args))) {
      # Orienta o usuario a utilizar a mediana preditiva.
      stop("The conditional mean is not finite for the estimated parameters. Use point = 'median'.")
    }
  }

  # Gera a matriz h x nsim de trajetorias futuras via simulate.garmaflex().
  draws <- simulate(
    object  = object,
    nsim    = nsim,
    seed    = seed,
    newdata = newdata,
    h       = h
  )

  # Define o algoritmo de quantil empirico:
  # - type = 1L para distribuicoes discretas (preserva valores inteiros exatos);
  # - type = 7L para distribuicoes continuas/mistas (interpolacao suave padrao R).
  q_type <- if (isTRUE(object$family$discrete) || identical(object$family$type, "Mixed")) 1L else 7L

  # Calcula os limites inferior e superior do intervalo preditivo para cada passo h.
  limits <- t(apply(
    draws,
    1L,
    stats::quantile,
    probs = c((1 - level) / 2, (1 + level) / 2),
    type  = q_type,
    names = FALSE
  ))

  # Calcula a previsao pontual (media amostral ou mediana empirica das simulacoes).
  center <- if (identical(point, "mean")) {
    # Media das nsim trajetorias em cada horizonte.
    rowMeans(draws)
  } else {
    # Mediana das nsim trajetorias em cada horizonte.
    apply(draws, 1L, stats::quantile, probs = 0.5, type = q_type, names = FALSE)
  }

  # Monta o data.frame final de previsao com horizonte, ponto e limites.
  out <- data.frame(
    h      = seq_len(nrow(draws)),
    center = center,
    lower  = limits[, 1L],
    upper  = limits[, 2L]
  )
  # Renomeia a segunda coluna para refletir o estimador pontual ("mean" ou "median").
  names(out)[2L] <- point
  # Retorna a tabela de previsoes.
  out
}
