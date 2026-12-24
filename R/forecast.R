# R/forecast.R: simulacao e previsao.

# ------------------------------------------------------------------------------
# Funcao interna: constroi o preditor linear futuro b_{n+1}, ..., b_{n+h}
# a partir de 'newdata' (quando ha covariaveis) ou de 'h' (quando y ~ 1).
# ------------------------------------------------------------------------------
future_design <- function(object, newdata, h, extra = TRUE) {
  # Se 'h' foi informado, valida que e um inteiro positivo unico.
  if (!is.null(h) && (!is.numeric(h) || length(h) != 1L ||
      !is.finite(h) || h < 1 || h != floor(h))) {
    # Interrompe com mensagem clara sobre o horizonte h.
    stop("h must be a positive integer.")
  }

  # Verifica se o modelo ajustado possui covariaveis alem do intercepto.
  has_covariates <- length(all.vars(object$terms)) > 0L || !is.null(object$additive) ||
    (extra && length(object$param_terms) > 0L)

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

  # Ajustes anteriores a 0.8.1 nao guardam os nomes das covariaveis.
  needed <- object$covariates
  if (is.null(needed)) {
    needed <- predictor_variables(object$terms, NULL, length(object$response))
  }
  check_newdata(newdata, needed)

  # Regressores dos demais parametros. O plug-in so usa mu e os dispensa.
  extra_design <- if (extra) future_extra_design(object, newdata) else list()

  # Se houver splines, reconstrói a base original sem reaprender os nós.
  if (!is.null(object$additive)) {
    # Reutiliza a parametrização centrada do ajuste.
    d <- garma_new_spline_design(object$additive, newdata)
    # Confere o horizonte explicitamente informado.
    if (!is.null(h) && h != nrow(d$X)) stop("h must match nrow(newdata).")
    # Retorna a base e o offset futuros.
    return(list(x = d$X, offset = d$offset, extra = extra_design))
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
  check_future_rows(x, newdata)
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
  list(x = x, offset = offset, extra = extra_design)
}

# Preditor futuro b na escala do link, com os coeficientes de 'object'.
future_baseline <- function(object, design) {
  # As bases de splines ja foram validadas em garma_new_spline_design().
  if (!is.null(object$additive)) {
    return(drop(design$x %*% object$beta) + design$offset)
  }
  b <- if (length(object$beta) > 0L) {
    unname(drop(design$x %*% object$beta) + design$offset)
  } else {
    design$offset
  }
  if (length(b) == 0L || any(!is.finite(b))) {
    stop("Invalid future covariates or non-finite predictor.")
  }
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
                               ...,
                               uncertainty = c("none", "parameters", "bootstrap"),
                               innovation = c("model", "residual"),
                               nboot = 200L) {
  uncertainty <- match.arg(uncertainty)
  innovation <- match.arg(innovation)
  simulate_paths(object, nsim, seed, newdata, h, uncertainty, innovation, nboot)
}

# Trajetorias futuras. Com 'observed', devolve tambem a log-densidade
# condicional dos valores observados em cada trajetoria.
simulate_paths <- function(object, nsim, seed, newdata, h, uncertainty,
                           innovation, nboot, observed = NULL) {
  if (!is.numeric(nboot) || length(nboot) != 1L ||
      !is.finite(nboot) || nboot < 2 || nboot != floor(nboot)) {
    stop("nboot must be an integer >= 2.")
  }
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
  if (innovation == "residual") object <- resample_innovations(object)
  sampler <- switch(uncertainty,
                    none = NULL,
                    parameters = parameter_sampler(object),
                    bootstrap = bootstrap_sampler(object, as.integer(nboot)))
  forecast_paths(object, newdata, h, mode = "simulation", nsim = nsim,
                 sampler = sampler, observed = observed)
}

# Uma passagem pela recursao futura. O historico de b, eta, mu e z depende dos
# parametros e, por isso, vem sempre do proprio 'object'.
forecast_path <- function(object, design, mode) {
  future <- future_baseline(object, design)
  horizon <- length(future)
  # Janela historica minima: m = max(ar_lags, ma_lags).
  m <- max(c(0L, object$ar_lags, object$ma_lags))
  history <- utils::tail(seq_along(object$response), m)
  past <- garma_history(object)
  unknown <- rep(NA_real_, horizon)
  extra <- forecast_extra(object, design, history)
  if (is.null(extra)) return(NULL)

  path <- walk_garma(
    b        = c(object$state$b[history], future),
    z        = c(object$z[history], unknown),
    y        = c(object$response[history], unknown),
    ar       = object$ar,
    ma       = object$ma,
    ar_lags  = object$ar_lags,
    ma_lags  = object$ma_lags,
    first    = m + 1L,
    family   = object$family,
    extra    = extra,
    ma_init  = past$ma_init,
    ma_scale = past$ma_scale,
    ar_type  = past$ar_type,
    mode     = mode,
    eta_init = c(past$eta[history], future),
    mu_init  = c(past$mu[history], unknown)
  )
  if (is.null(path)) return(NULL)
  ix <- m + seq_len(horizon)
  if (mode == "plugin") {
    # mu pode ser a mediana ou outro quantil; o nome e mantido.
    return(data.frame(h = seq_len(horizon), mu = path$mu[ix], eta = path$eta[ix]))
  }
  list(y = path$y[ix], mu = path$mu[ix], extra = extra_at(extra, ix))
}

# log d(observado | mu da trajetoria); -Inf fora do suporte da familia.
path_log_density <- function(family, path, observed) {
  out <- rep(-Inf, length(observed))
  ok <- which(vapply(observed, valid_response, logical(1), family = family))
  if (length(ok)) {
    out[ok] <- suppressWarnings(do.call(
      family$d,
      c(list(observed[ok], mu = path$mu[ok]), extra_at(path$extra, ok), list(log = TRUE))
    ))
  }
  out
}

# Plug-in: uma passagem deterministica. Simulacao: matriz h x nsim. Com
# 'sampler', cada trajetoria usa um conjunto de parametros.
forecast_paths <- function(object, newdata, h, mode, nsim = 1L, sampler = NULL,
                           observed = NULL) {
  design <- future_design(object, newdata, h, extra = mode != "plugin")
  if (mode == "plugin") {
    out <- forecast_path(object, design, mode)
    if (is.null(out)) {
      stop("Invalid plug-in forecast. Check the domain of mu and that lag_transform accepts it.")
    }
    return(out)
  }

  # Com parametros sorteados, um sorteio invalido e refeito.
  attempts <- if (is.null(sampler)) 1L else 100L
  draws <- matrix(NA_real_, nrow = nrow(design$x), ncol = nsim)
  log_density <- if (!is.null(observed)) draws
  rejected <- 0L
  for (i in seq_len(nsim)) {
    for (attempt in seq_len(attempts)) {
      model <- if (is.null(sampler)) object else sampler(i, attempt)
      path <- if (is.null(model)) NULL else forecast_path(model, design, mode)
      if (!is.null(path)) break
      rejected <- rejected + 1L
    }
    if (is.null(path)) {
      stop("Path ", i, " was invalid during simulation. ",
           "Check model stability, future covariates and lag_transform.")
    }
    draws[, i] <- path$y
    if (!is.null(observed)) {
      log_density[, i] <- path_log_density(model$family, path, observed)
    }
  }
  if (rejected > 0.1 * (nsim + rejected)) {
    warning(round(100 * rejected / (nsim + rejected)),
            "% of the parameter draws were rejected (invalid or unstable model).",
            call. = FALSE)
  }
  if (is.null(observed)) draws else list(draws = draws, log_density = log_density)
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
                              method = c("simulation", "plugin"),
                              uncertainty = c("none", "parameters", "bootstrap"),
                              innovation = c("model", "residual"),
                              nboot = 200L) {
  # Aceita tambem a grafia do generico simulate(). Um metodo desconhecido
  # deve falhar explicitamente, em vez de cair na simulacao.
  if (identical(method, "simulate")) method <- "simulation"
  method <- match.arg(method)
  uncertainty <- match.arg(uncertainty)
  innovation <- match.arg(innovation)
  if (method == "plugin") {
    if (uncertainty != "none" || innovation != "model") {
      stop("uncertainty and innovation require method = 'simulation'.")
    }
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

  # Se point == "auto", usa a mediana nas familias que a definem (como DLS e
  # KUM_Q(tau = 0.5)) e quando a media nao e finita; nas demais, usa a media.
  has_median <- is.function(object$family$median)
  mean_ok <- if (point == "median" || (point == "auto" && has_median)) TRUE else
    finite_mean_ahead(object, newdata, h)
  if (identical(point, "auto")) {
    point <- if (has_median || !mean_ok) "median" else "mean"
  }

  # Algumas familias nao tem media finita (ex.: DLS("t") e TF com nu <= 1).
  if (identical(point, "mean") && !mean_ok) {
    stop("The conditional mean is not finite for the estimated parameters. Use point = 'median'.")
  }

  # Gera a matriz h x nsim de trajetorias futuras via simulate.garmaflex().
  draws <- simulate(
    object  = object,
    nsim    = nsim,
    seed    = seed,
    newdata = newdata,
    h       = h,
    uncertainty = uncertainty,
    innovation  = innovation,
    nboot       = nboot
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

# Grafico da serie com a previsao por simulacao e o intervalo preditivo.
plot_forecast <- function(object, newdata = NULL, h = NULL, ..., last = 60L,
                          observed = NULL, xlab = "t", ylab = "y", main = NULL) {
  if (!inherits(object, "garmaflex")) stop("object must be a garmaflex fit.")
  if (!is.numeric(last) || length(last) != 1L || !is.finite(last) || last < 1) {
    stop("last must be a positive number.")
  }
  forecast <- predict(object, newdata = newdata, h = h, ..., method = "simulation")
  if (!is.null(observed) &&
      (!is.numeric(observed) || length(observed) != nrow(forecast))) {
    stop("observed must have one value per forecast step.")
  }
  n <- length(object$response)
  past <- seq.int(max(1, n - last + 1), n)
  future <- n + forecast$h
  center <- forecast[[2L]]
  graphics::plot(past, object$response[past], type = "l", xlab = xlab, ylab = ylab,
                 main = main, xlim = c(past[1L], n + nrow(forecast)),
                 ylim = range(object$response[past], forecast$lower,
                              forecast$upper, observed, na.rm = TRUE))
  # Barras verticais tambem aparecem quando ha um unico horizonte.
  graphics::segments(future, forecast$lower, future, forecast$upper,
                     col = "grey75", lwd = 3)
  graphics::lines(future, center, type = "o", pch = 16, cex = 0.6,
                  col = "steelblue", lwd = 2)
  if (!is.null(observed)) graphics::points(future, observed, pch = 1)
  invisible(forecast)
}
