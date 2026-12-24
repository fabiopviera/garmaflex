# R/diag-envelope.R: envelope simulado.

# ------------------------------------------------------------------------------
# Funcao exportada: garma_envelope()
#   - Simula 'nsim' series sob o modelo ajustado (mantendo o trecho condicionado
#     e respeitando ar_type, ma_init e ma_scale do objeto original);
#   - Reajusta o mesmo modelo GARMA a cada serie simulada (com hessian = FALSE
#     para velocidade) e extrai seus residuos quantilicos;
#   - Calcula bandas ponto a ponto (inferior, mediana e superior) nos quantis
#     teoricos da normal ou meio-normal.
# ------------------------------------------------------------------------------
garma_envelope <- function(object,
                           nsim = 199L,
                           level = 0.95,
                           type = c("half-normal", "normal", "both", "exponential"),
                           seed = NULL,
                           plot = TRUE,
                           show_out = FALSE,
                           residual_type = c("quantile", "cox-snell")) {
  # Valida o tipo de painel desejado ("half-normal", "normal" ou "both").
  # Permite escolher diretamente o envelope exponencial.
  default_type <- missing(type)
  # Valida os nomes e preserva as escolhas existentes.
  type <- match.arg(type)
  # Se o usuário pede a distribuição de referência exponencial, usa Cox-Snell.
  if (type == "exponential" && missing(residual_type)) residual_type <- "cox-snell"
  # Cox-Snell tem referência exponencial; meio-normal só vale para quantílicos.
  residual_type <- match.arg(residual_type)
  # O padrão passa a ser exponencial quando a escala Cox-Snell foi explicitamente escolhida.
  if (default_type && residual_type == "cox-snell") type <- "exponential"
  # Aceita normal como sinônimo anterior, mas rotula o painel corretamente.
  if (type == "normal" && residual_type == "cox-snell") type <- "exponential"
  # Evita comparar resíduos com uma distribuição de referência incorreta.
  if ((residual_type == "cox-snell") != (type == "exponential")) stop("Use an exponential envelope for Cox-Snell and normal/half-normal for quantile residuals.")
  # Garante que 'object' e um ajuste valido com desenho de treino salvo.
  if (!inherits(object, "garmaflex") || is.null(object$training_design)) {
    # Interrompe se o objeto nao foi ajustado por garma_fit().
    stop("Supply an object fitted by garma_fit().")
  }
  # Exige convergencia do modelo original antes de simular bandas de referencia.
  if (!isTRUE(object$convergence == 0L)) {
    # Evita construir envelope a partir de estimativas nao convergidas.
    stop("The original fit must have converged (convergence == 0).")
  }
  # Valida que 'nsim' e um inteiro >= 2.
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
      nsim < 2 || nsim != floor(nsim)) {
    # Pelo menos 2 replicas sao necessarias para formar limites empiricos.
    stop("nsim must be an integer >= 2.")
  }
  # Converte nsim explicitamente para inteiro.
  nsim <- as.integer(nsim)
  # Valida o nivel de cobertura das bandas em (0, 1).
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    # Interrompe se 'level' estiver fora do intervalo aberto (0, 1).
    stop("level must be a number strictly between 0 and 1.")
  }

  # Se 'seed' foi informado, isola seu efeito para restaurar .Random.seed ao sair.
  if (!is.null(seed)) {
    # Salva a semente global atual, se existir.
    old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    # Restaura automaticamente ao encerrar a funcao.
    on.exit({
      if (!is.null(old_seed)) {
        # Devolve a semente global original.
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        # Remove a semente se nao existia antes.
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    # Fixa a semente solicitada para o envelope.
    set.seed(seed)
  }

  # Recupera os indices efetivos 'keep' e os residuos quantilicos observados.
  ix <- object$keep
  observed <- residuals(object, type = residual_type)[ix]
  # Garante que todos os residuos observados sao finitos.
  if (!all(is.finite(observed))) {
    # Interrompe se houver residuos observados invalidos.
    stop("Observed residuals contain non-finite values.")
  }

  # Recupera a matriz de desenho, o offset e o controle salvos no ajuste original.
  design <- object$training_design
  # Usa a mesma inicializacao da previsao, inclusive para ajustes antigos.
  past <- garma_history(object)

  # Funcao auxiliar: reajusta o mesmo modelo GARMA a uma serie simulada 'y_sim'.
  refit_sim <- function(y_sim, opt_name, ctrl) {
    # Chama fit_garma_design com argumentos nomeados, sem Hessiana e sem trace.
    suppressWarnings(
      fit_garma_design(
        y         = y_sim,
        x         = design$x,
        offset    = design$offset,
        dist      = object$family,
        ar_lags   = object$ar_lags,
        ma_lags   = object$ma_lags,
        condition = ix[1L] - 1L,
        ma_init   = past$ma_init,
        ma_scale  = past$ma_scale,
        ar_type   = past$ar_type,
        start     = coef(object),
        optimizer = opt_name,
        control   = ctrl,
        hessian   = FALSE,
        trace     = "none",
        method    = if (identical(opt_name, object$optimizer) && opt_name == "optim" && !is.null(object$optim_method)) object$optim_method else "BFGS",
        penalty   = object$design_penalty,
        gradient  = object$gradient,
        extra_design = design$extra
      )
    )
  }

  # Funcao auxiliar: gera uma replica completa (simula serie -> reajusta -> residuos).
  replicate_one <- function() {
    # 1) Simula a serie condicional a partir de ix[1L] mantendo o historico 1:(ix[1L]-1).
    path <- walk_garma(
      b        = object$state$b,
      z        = object$z,
      y        = object$response,
      ar       = object$ar,
      ma       = object$ma,
      ar_lags  = object$ar_lags,
      ma_lags  = object$ma_lags,
      first    = ix[1L],
      family   = object$family,
      extra    = object$state$extra,
      ma_init  = past$ma_init,
      ma_scale = past$ma_scale,
      ar_type  = past$ar_type,
      mode     = "simulation",
      eta_init = past$eta,
      mu_init  = past$mu
    )
    # Se a simulacao falhou (ex.: trajetoria instavel), marca erro na replica.
    if (is.null(path)) {
      stop("Invalid parametric simulation.")
    }
    # Substitui apenas o trecho efetivo pela serie simulada, mantendo o condicionamento.
    y_sim <- object$response
    y_sim[ix] <- path$y[ix]

    # 2) Reajusta o modelo com o mesmo otimizador do ajuste original.
    fit_rep <- tryCatch(
      refit_sim(y_sim, object$optimizer, design$control),
      error = function(e) NULL
    )
    # Se nao convergiu, tenta automaticamente o otimizador alternativo como plano B.
    if (!isTRUE(fit_rep$convergence == 0L)) {
      alt_opt <- if (identical(object$optimizer, "nlminb")) "optim" else "nlminb"
      fit_rep <- refit_sim(y_sim, alt_opt, list())
    }
    # Se ainda assim nao convergiu, descarta esta replica.
    if (!isTRUE(fit_rep$convergence == 0L)) {
      stop("The replicate refit did not converge.")
    }

    # 3) Extrai os residuos quantilicos da replica reajustada.
    r_rep <- residuals(fit_rep, type = residual_type)[ix]
    # Garante que todos os residuos simulados sao finitos.
    if (!all(is.finite(r_rep))) {
      stop("Invalid simulated residuals.")
    }
    # Retorna o vetor de residuos desta replica.
    r_rep
  }

  # Matriz que armazenara os residuos simulados (linhas = n_efetivo, colunas = nsim).
  simulated <- matrix(NA_real_, nrow = length(ix), ncol = nsim)
  # Vetor para registrar eventuais mensagens de erro das replicas descartadas.
  failures <- rep(NA_character_, nsim)

  # Executa as 'nsim' replicas de forma protegida.
  for (i in seq_len(nsim)) {
    # Captura qualquer erro individual sem interromper as demais replicas.
    res_i <- tryCatch(replicate_one(), error = function(e) e)
    # Se ocorreu erro, guarda a mensagem; caso contrario, salva os residuos.
    if (inherits(res_i, "error")) {
      failures[i] <- conditionMessage(res_i)
    } else {
      simulated[, i] <- res_i
    }
  }

  # Filtra apenas as replicas bem-sucedidas.
  ok <- is.na(failures)
  # Exige no minimo 2 replicas validas para construir o envelope.
  if (sum(ok) < 2L) {
    stop("Fewer than two valid envelope replicates. First error: ", failures[!ok][1L])
  }
  # Se algumas replicas falharam, avisa o usuario mantendo o resultado disponivel.
  if (any(!ok)) {
    warning(sum(!ok), " replicate(s) discarded out of ", nsim,
            ". Inspect $failures in the returned object.", call. = FALSE)
  }
  # Mantem apenas as colunas validas da matriz simulada.
  simulated <- simulated[, ok, drop = FALSE]

  # Define quais paineis serao montados ("normal", "half-normal" ou ambos).
  types <- if (identical(type, "both")) c("normal", "half-normal") else type

  # Monta a tabela de coordenadas teoricas, bandas e residuos ordenados por painel.
  panels <- stats::setNames(lapply(types, function(panel_name) {
    # Indica se o painel atual e half-normal (usa valor absoluto dos residuos).
    is_half <- identical(panel_name, "half-normal")
    # Seleciona residuos observados e simulados na escala do painel.
    r_obs <- if (is_half) abs(observed) else observed
    r_sim <- if (is_half) abs(simulated) else simulated
    # Ordena cada coluna simulada (cada replica) de forma crescente.
    ordered_sim <- apply(r_sim, 2L, sort)
    # Calcula os quantis ponto a ponto (inferior, mediana e superior) por estatistica de ordem.
    bounds <- apply(
      ordered_sim,
      1L,
      stats::quantile,
      probs = c((1 - level) / 2, 0.5, (1 + level) / 2)
    )
    # Gera probabilidades de plotagem de Blom/ppoints para os quantis teoricos.
    probs <- stats::ppoints(length(r_obs))
    # Ordena os residuos observados preservando os indices originais da serie.
    rank_order <- order(r_obs)
    sorted_obs <- r_obs[rank_order]
    # Monta o data.frame completo do painel.
    data.frame(
      x               = if (residual_type == "cox-snell") stats::qexp(probs) else stats::qnorm(if (is_half) (1 + probs) / 2 else probs),
      lower           = bounds[1L, ],
      median          = bounds[2L, ],
      upper           = bounds[3L, ],
      residuals       = sorted_obs,
      index           = ix[rank_order],
      signed_residual = observed[rank_order],
      outside         = sorted_obs < bounds[1L, ] | sorted_obs > bounds[3L, ]
    )
  }), types)

  # Separa um resumo com apenas os pontos que cairam fora das bandas por painel.
  outside <- lapply(panels, function(df) df[df$outside, , drop = FALSE])

  # Constroi o objeto S3 da classe "garma_envelope".
  result <- structure(
    list(
      panels   = panels,
      outside  = outside,
      show_out = show_out,
      nsim     = nsim,
      valid    = sum(ok),
      failures = failures[!ok],
      level    = level,
      residual_type = residual_type,
      # Guarda a especificacao usada tanto para simular quanto para reajustar.
      ar_type  = past$ar_type
    ),
    class = "garma_envelope"
  )

  # Se plot = TRUE, desenha o grafico imediatamente e retorna o objeto invisivelmente.
  if (isTRUE(plot)) {
    graphics::plot(result)
    return(invisible(result))
  }
  # Caso plot = FALSE, retorna o objeto diretamente.
  result
}

# ------------------------------------------------------------------------------
# Metodo S3 plot() para objetos "garma_envelope": desenha o(s) grafico(s) de
# envelope simulado com faixa sombreada, curva mediana e destaque de pontos fora.
# ------------------------------------------------------------------------------
plot.garma_envelope <- function(x,
                                xlab = "Theoretical quantiles",
                                ylab = NULL,
                                main = NULL,
                                ylim = NULL,
                                ...,
                                show_out = isTRUE(x$show_out)) {
  # Se ha dois paineis (normal e half-normal), divide a janela lado a lado.
  if (length(x$panels) > 1L) {
    # Salva a configuracao grafica anterior e restaura ao sair.
    old_par <- graphics::par(mfrow = c(1L, length(x$panels)))
    on.exit(graphics::par(old_par), add = TRUE)
  }

  # Percorre cada painel armazenado no objeto envelope.
  for (panel_name in names(x$panels)) {
    # Extrai o data.frame de coordenadas do painel atual.
    d <- x$panels[[panel_name]]
    # Define rotulos padrao em portugues conforme o tipo de painel.
    default_y <- if (!identical(panel_name, "half-normal")) "Ordered residuals" else "Ordered |residuals|"
    default_main <- if (identical(x$residual_type, "cox-snell")) "Exponential Q-Q plot" else if (identical(panel_name, "normal")) "Normal Q-Q plot" else "Half-normal plot"

    # Abre a area grafica com limites cobrindo as bandas e todos os residuos.
    graphics::plot(
      d$x,
      d$residuals,
      type = "n",
      ylim = if (is.null(ylim)) range(d$lower, d$upper, d$residuals) else ylim,
      xlab = xlab,
      ylab = if (is.null(ylab)) default_y else ylab,
      main = if (is.null(main)) default_main else main,
      ...
    )
    # Desenha a faixa sombreada do envelope entre os limites inferior e superior.
    graphics::polygon(
      c(d$x, rev(d$x)),
      c(d$lower, rev(d$upper)),
      border = NA,
      col    = "#D7EAEB"
    )
    # Desenha a curva mediana simulada como linha central de referencia.
    graphics::lines(d$x, d$median, col = "#087A85", lwd = 2)
    # Plota os residuos quantilicos ordenados do modelo ajustado.
    graphics::points(d$x, d$residuals, pch = 16, cex = 0.65)

    # Se show_out = TRUE, destaca em vermelho os pontos fora da banda e mostra contagem.
    if (isTRUE(show_out)) {
      out_idx <- d$residuals < d$lower | d$residuals > d$upper
      # Sobrepoe pontos destacados para facilitar a identificacao visual.
      graphics::points(
        d$x[out_idx],
        d$residuals[out_idx],
        pch = 16,
        col = "#BD452A",
        cex = 0.95
      )
      # Adiciona legenda discreta informando quantos pontos ficaram fora.
      graphics::legend(
        "topleft",
        legend = sprintf("%d/%d outside (%.1f%%)", sum(out_idx), nrow(d), 100 * mean(out_idx)),
        pch    = 16,
        col    = "#BD452A",
        bty    = "n",
        cex    = 0.8
      )
    }

    # Adiciona subtitulo informando nivel de confianca e numero de replicas validas.
    graphics::mtext(
      sprintf("Pointwise envelope: %g%% (%d/%d replicates)", 100 * x$level, x$valid, x$nsim),
      side = 3,
      line = 0.25,
      cex  = 0.75
    )
  }
  # Retorna o objeto envelope invisivelmente.
  invisible(x)
}
