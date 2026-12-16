# ==============================================================================
# ARQUIVO: R/diagnostics.R
# OBJETIVO: Fornecer ferramentas completas de diagnostico e selecao de modelos
#           GARMA coerentes com a metodologia de Benjamin et al. (2003):
#   1) garma_diagnostics(): painel 2x2 de residuos quantilicos + momentos +
#      testes de autocorrelacao de Ljung-Box;
#   2) garma_centiles()   : curvas de centis condicionais ao longo do tempo
#      (para qualquer familia com funcao quantilica q, do gamlss.dist ou propria);
#   3) garma_select()     : selecao automatica em grade de ordens (ar_lags, ma_lags)
#      mantendo EXATAMENTE o mesmo periodo de condicionamento 'condition' entre
#      todos os modelos candidatos (requisito para AIC/BIC/AICc validos).
# ==============================================================================

# ------------------------------------------------------------------------------
# Funcao exportada: garma_diagnostics()
# Avalia a adequacao dos residuos quantilicos (media ~ 0, variancia ~ 1,
# assimetria ~ 0, curtose ~ 3 e ausencia de autocorrelacao residual).
# ------------------------------------------------------------------------------
garma_diagnostics <- function(object,
                              lags = c(5L, 10L, 15L, 20L),
                              lag.max = 20L,
                              seed = NULL,
                              plot = TRUE) {
  # Valida que 'object' e um modelo ajustado da classe "garmaflex".
  if (!inherits(object, "garmaflex")) {
    stop("object deve ser um modelo ajustado por garma_fit().")
  }
  # Extrai os residuos quantilicos no trecho efetivo 'keep'.
  ix <- object$keep
  r <- residuals(object, type = "quantile", seed = seed)[ix]
  # Garante que todos os residuos sao finitos.
  if (length(r) == 0L || any(!is.finite(r))) {
    stop("Residuos quantilicos invalidos para diagnostico.")
  }

  # Calcula os quatro primeiros momentos empiricos dos residuos quantilicos.
  m1 <- mean(r)
  s1 <- stats::sd(r)
  # Assimetria amostral (esperada proxima de 0 sob N(0, 1)).
  skew <- mean(((r - m1) / s1)^3)
  # Curtose amostral (esperada proxima de 3 sob N(0, 1)).
  kurt <- mean(((r - m1) / s1)^4)
  # Agrupa os momentos em um vetor nomeado legivel.
  moments <- c(mean = m1, sd = s1, skewness = skew, kurtosis = kurt)

  # Numero de parametros dinamicos (AR + MA) para ajustar graus de liberdade do Ljung-Box.
  fitdf <- length(object$ar_lags) + length(object$ma_lags)
  # Filtra apenas defasagens validas (positivas e estritamente menores que n_efetivo).
  valid_lags <- sort(unique(as.integer(lags[lags >= 1 & lags < length(r)])))
  # Aplica o teste de Ljung-Box para cada defasagem solicitada.
  lb_rows <- lapply(valid_lags, function(L) {
    # So desconta fitdf quando a defasagem L e estritamente maior que fitdf.
    df_adj <- if (L > fitdf) fitdf else 0L
    # Executa stats::Box.test() do tipo Ljung-Box.
    tst <- stats::Box.test(r, lag = L, type = "Ljung-Box", fitdf = df_adj)
    # Organiza o resultado em uma linha de data.frame.
    data.frame(
      lag       = L,
      statistic = unname(tst$statistic),
      df        = unname(tst$parameter),
      p.value   = unname(tst$p.value)
    )
  })
  # Combina todas as linhas de Ljung-Box em uma unica tabela.
  ljung_box <- if (length(lb_rows) > 0L) do.call(rbind, lb_rows) else data.frame()

  # Calcula as funcoes de autocorrelacao (ACF) e autocorrelacao parcial (PACF).
  max_l <- min(as.integer(lag.max), length(r) - 1L)
  acf_obj <- stats::acf(r, lag.max = max_l, plot = FALSE)
  pacf_obj <- stats::pacf(r, lag.max = max_l, plot = FALSE)

  # Se plot = TRUE, desenha um painel diagnostico 2x2 limpo em R base.
  if (isTRUE(plot)) {
    # Salva configuracao grafica atual e restaura automaticamente ao sair.
    old_par <- graphics::par(mfrow = c(2L, 2L), mar = c(4, 4, 2.5, 1))
    on.exit(graphics::par(old_par), add = TRUE)

    # Painel 1: Residuos quantilicos ao longo do tempo com faixas +/- 2 e +/- 3.
    graphics::plot(
      ix, r,
      type = "l",
      col  = "#087A85",
      xlab = "Indice temporal (t)",
      ylab = "Residuo quantilico",
      main = "Residuos ao longo do tempo"
    )
    graphics::abline(h = 0, col = "gray35", lty = 1)
    graphics::abline(h = c(-2, 2), col = "#BD452A", lty = 2)
    graphics::abline(h = c(-3, 3), col = "#BD452A", lty = 3)

    # Painel 2: ACF dos residuos quantilicos (verifica dependencia residual).
    graphics::plot(acf_obj, main = "ACF dos residuos")

    # Painel 3: PACF dos residuos quantilicos.
    graphics::plot(pacf_obj, main = "PACF dos residuos")

    # Painel 4: Histograma dos residuos sobreposto pela densidade teorica N(0, 1).
    graphics::hist(
      r,
      probability = TRUE,
      col         = "#D7EAEB",
      border      = "white",
      xlab        = "Residuo quantilico",
      main        = "Distribuicao dos residuos vs. N(0,1)"
    )
    # Sobrepoe a curva teorica da normal padrao.
    grid_x <- seq(min(r, -3.5), max(r, 3.5), length.out = 200L)
    graphics::lines(grid_x, stats::dnorm(grid_x), col = "#BD452A", lwd = 2)
  }

  # Monta e retorna o objeto de diagnostico.
  structure(
    list(
      residuals = r,
      index     = ix,
      moments   = moments,
      ljung_box = ljung_box,
      acf       = acf_obj,
      pacf      = pacf_obj
    ),
    class = "garma_diagnostics"
  )
}

# ------------------------------------------------------------------------------
# Metodo S3 print() para "garma_diagnostics": exibe momentos e tabela Ljung-Box.
# ------------------------------------------------------------------------------
print.garma_diagnostics <- function(x, digits = 4L, ...) {
  # Imprime os quatro momentos dos residuos quantilicos (referencia: 0, 1, 0, 3).
  cat("Diagnostico dos residuos quantilicos (referencia N(0,1): media=0, dp=1, assim=0, curt=3)\n")
  print(round(x$moments, digits = digits))
  # Imprime a tabela de testes de Ljung-Box se houver defasagens testadas.
  if (nrow(x$ljung_box) > 0L) {
    cat("\nTeste de Ljung-Box para autocorrelacao residual:\n")
    print(x$ljung_box, row.names = FALSE, digits = digits)
  }
  invisible(x)
}

# ------------------------------------------------------------------------------
# Funcao exportada: garma_centiles()
# Calcula curvas de centis condicionais ao longo do tempo (ex.: 5%, 25%, 50%,
# 75%, 95%) usando a funcao quantilica 'q' da familia ajustada e mede a
# calibracao empirica (% de observacoes reais abaixo de cada curva).
# ------------------------------------------------------------------------------
garma_centiles <- function(object,
                           cent = c(5, 25, 50, 75, 95),
                           plot = TRUE,
                           xlab = "Indice temporal (t)",
                           ylab = "Resposta (y)",
                           main = NULL,
                           ...) {
  # Valida que 'object' e um modelo ajustado da classe "garmaflex".
  if (!inherits(object, "garmaflex")) {
    stop("object deve ser um modelo ajustado por garma_fit().")
  }
  # Verifica se a familia possui funcao quantilica q disponivel.
  qfun <- object$family$q
  if (!is.function(qfun)) {
    stop("A familia ", object$family$id, " nao possui funcao quantilica 'q' disponivel. ",
         "Forneca 'q' em garma_family() ou distribution$q.")
  }
  # Valida que 'cent' contem percentuais estritamente entre 0 e 100.
  if (!is.numeric(cent) || length(cent) == 0L || any(!is.finite(cent) | cent <= 0 | cent >= 100)) {
    stop("cent deve conter valores numericos estritamente entre 0 e 100.")
  }
  # Ordena os percentuais solicitados e remove eventuais duplicatas.
  cent <- sort(unique(cent))

  # Recupera os indices efetivos 'keep', a serie observada e os parametros estimados.
  ix <- object$keep
  y_obs <- object$response[ix]
  mu_hat <- object$state$mu[ix]
  extra <- object$state$extra

  # Inicializa matriz de curvas de centis (linhas = tempo em keep, colunas = centis).
  curves <- matrix(NA_real_, nrow = length(ix), ncol = length(cent))
  colnames(curves) <- paste0("C", cent)
  # Vetor que armazenara o percentual empirico de observacoes abaixo de cada curva.
  empirical <- numeric(length(cent))
  names(empirical) <- paste0("C", cent)

  # Avalia a funcao quantilica da familia para cada centil desejado.
  for (j in seq_along(cent)) {
    # Converte percentual (ex.: 95) para probabilidade acumulada (0.95).
    prob_j <- cent[j] / 100
    # Calcula o quantil condicional Q(prob_j | mu_t, extra) em todos os t de keep.
    # Algumas funcoes q dimensionam a resposta pelo tamanho de p.
    # Envie um p por instante, inclusive para familias salvas em ajustes antigos.
    probs <- rep.int(prob_j, length(mu_hat))
    q_vals <- tryCatch(do.call(qfun, c(list(probs, mu = mu_hat), extra)),
                       error = function(e) NULL)
    # Preserve funcoes personalizadas que so aceitam chamadas escalares.
    # Nunca recicle o primeiro resultado ao preencher a coluna inteira.
    if (is.null(q_vals) || length(q_vals) != length(mu_hat)) {
      q_vals <- vapply(mu_hat, function(m) {
        valor <- do.call(qfun, c(list(prob_j, mu = m), extra))
        if (!is.numeric(valor) || length(valor) != 1L)
          stop("A funcao q deve fornecer um quantil numerico por observacao.")
        valor
      }, numeric(1))
    }
    if (!is.numeric(q_vals) || any(!is.finite(q_vals)))
      stop("A funcao q retornou um centil invalido para C", cent[j], ".")
    # Salva a curva na j-esima coluna da matriz.
    curves[, j] <- q_vals
    # Calcula a proporcao percentual de observacoes reais abaixo (ou iguais) ao centil.
    empirical[j] <- 100 * mean(y_obs <= q_vals)
  }

  # Tabela comparando o percentual teorico vs. empirico de cada curva.
  calibration <- data.frame(
    centile   = cent,
    empirical = unname(empirical)
  )

  # Se plot = TRUE, desenha a serie observada com as curvas de centis sobrepostas.
  if (isTRUE(plot)) {
    # Define titulo padrao informando a familia do modelo.
    title_txt <- if (is.null(main)) {
      paste("Curvas de centis condicionais -", object$family$id)
    } else {
      main
    }
    # Abre o grafico com limites verticais cobrindo y e todas as curvas de centis.
    graphics::plot(
      ix, y_obs,
      type = "p",
      pch  = 16,
      cex  = 0.65,
      col  = "gray30",
      ylim = range(y_obs, curves, na.rm = TRUE),
      xlab = xlab,
      ylab = ylab,
      main = title_txt,
      ...
    )
    # Paleta limpa para diferenciar as curvas de centis.
    cols <- grDevices::hcl.colors(length(cent), palette = "Dark 3")
    # Desenha cada curva de centil (destacando a mediana C50 se presente).
    for (j in seq_along(cent)) {
      lw <- if (cent[j] == 50) 2.2 else 1.4
      lt <- if (cent[j] == 50) 1L else 2L
      graphics::lines(ix, curves[, j], col = cols[j], lwd = lw, lty = lt)
    }
    # Adiciona legenda mostrando cada centil e sua cobertura empirica observada.
    graphics::legend(
      "topright",
      legend = sprintf("C%g%% (emp: %.1f%%)", cent, empirical),
      col    = cols,
      lwd    = ifelse(cent == 50, 2.2, 1.4),
      lty    = ifelse(cent == 50, 1L, 2L),
      bty    = "n",
      cex    = 0.78
    )
  }

  # Retorna a matriz de curvas, os indices temporais e a tabela de calibracao.
  structure(
    list(
      index       = ix,
      response    = y_obs,
      centiles    = curves,
      calibration = calibration
    ),
    class = "garma_centiles"
  )
}

# ------------------------------------------------------------------------------
# Funcao exportada: garma_select()
# Realiza busca em grade sobre combinacoes de defasagens (ar_lags, ma_lags)
# usando um periodo de condicionamento 'condition' COMUM a todos os modelos,
# garantindo que AIC, BIC e AICc comparem exatamente as mesmas observacoes.
# ------------------------------------------------------------------------------
garma_select <- function(formula,
                         data,
                         family = gamlss.dist::NO,
                         ar_grid = list(integer(), 1L, 1:2),
                         ma_grid = list(integer(), 1L, 1:2),
                         criterion = c("AIC", "BIC", "AICc"),
                         condition = NULL,
                         refit_best = TRUE,
                         trace = FALSE,
                         ...,
                         hessian = TRUE) {
  # Valida o criterio de selecao escolhido pelo usuario.
  criterion <- match.arg(criterion)
  # Valida que ar_grid e ma_grid sao listas nao vazias de vetores de defasagens.
  if (!is.list(ar_grid) || length(ar_grid) == 0L || !is.list(ma_grid) || length(ma_grid) == 0L) {
    stop("ar_grid e ma_grid devem ser listas nao vazias de vetores de defasagens (ex.: list(integer(), 1L, 1:2)).")
  }

  # Determina o maior lag presente em toda a grade para fixar um 'condition' comum.
  all_lags <- c(0L, unlist(ar_grid, use.names = FALSE), unlist(ma_grid, use.names = FALSE))
  max_grid_lag <- as.integer(max(all_lags))
  # Se o usuario nao informou 'condition', usa o minimo comum a toda a grade.
  common_condition <- if (is.null(condition)) max_grid_lag else as.integer(condition)
  # Garante que 'condition' informado e pelo menos tao grande quanto o maior lag da grade.
  if (common_condition < max_grid_lag) {
    stop("condition (", common_condition, ") deve ser >= ao maior lag da grade (", max_grid_lag, ").")
  }

  # Funcao auxiliar para formatar um vetor de lags como texto curto (ex.: "1,2" ou "0").
  fmt_lags <- function(v) {
    if (length(v) == 0L) "nenhum" else paste(sort(as.integer(v)), collapse = ",")
  }

  # Inicializa listas para armazenar linhas da tabela de comparacao e especificacoes.
  rows <- list()
  specs <- list()
  counter <- 0L

  # Percorre todas as combinacoes (ar_lags, ma_lags) da grade cartesiana.
  for (ar_l in ar_grid) {
    for (ma_l in ma_grid) {
      # Avanca o identificador da combinacao atual.
      counter <- counter + 1L
      # Armazena os vetores de lags desta combinacao para eventual reajuste final.
      specs[[counter]] <- list(ar_lags = ar_l, ma_lags = ma_l)

      # Ajusta o candidato com hessian = FALSE para acelerar a busca em grade.
      fit_i <- tryCatch(
        suppressWarnings(
          garma_fit(
            formula   = formula,
            data      = data,
            family    = family,
            ar_lags   = ar_l,
            ma_lags   = ma_l,
            condition = common_condition,
            hessian   = FALSE,
            trace     = trace,
            ...
          )
        ),
        error = function(e) e
      )

      # Se ocorreu erro no ajuste deste candidato, registra linha com NAs e mensagem.
      if (inherits(fit_i, "error")) {
        rows[[counter]] <- data.frame(
          id          = counter,
          ar_lags     = fmt_lags(ar_l),
          ma_lags     = fmt_lags(ma_l),
          k           = NA_integer_,
          nobs        = NA_integer_,
          logLik      = NA_real_,
          AIC         = NA_real_,
          BIC         = NA_real_,
          AICc        = NA_real_,
          convergence = NA_integer_,
          stable      = NA,
          error       = conditionMessage(fit_i),
          stringsAsFactors = FALSE
        )
      } else {
        # Extrai logLik, numero de parametros k e tamanho efetivo n_ef.
        ll <- as.numeric(logLik(fit_i))
        k_par <- length(coef(fit_i))
        n_ef <- nobs(fit_i)
        # Calcula AIC, BIC e AICc (corrigido para amostras finitas).
        aic_val <- -2 * ll + 2 * k_par
        bic_val <- -2 * ll + log(n_ef) * k_par
        aicc_val <- if (n_ef > k_par + 1L) {
          aic_val + (2 * k_par * (k_par + 1)) / (n_ef - k_par - 1)
        } else {
          Inf
        }
        # Verifica se todas as raizes AR e MA estao estritamente fora do circulo unitario.
        is_stable <- admissible_roots(fit_i$roots)

        # Registra as metricas completas deste candidato na tabela.
        rows[[counter]] <- data.frame(
          id          = counter,
          ar_lags     = fmt_lags(ar_l),
          ma_lags     = fmt_lags(ma_l),
          k           = k_par,
          nobs        = n_ef,
          logLik      = ll,
          AIC         = aic_val,
          BIC         = bic_val,
          AICc        = aicc_val,
          convergence = fit_i$convergence,
          stable      = is_stable,
          error       = "",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Consolida todos os candidatos em um unico data.frame.
  table_df <- do.call(rbind, rows)
  # A mesma regra governa a ordenacao e a escolha. Mantem na tabela
  # os ajustes instaveis, os que falharam e os de AICc indefinido.
  table_df$eligible <- table_df$convergence %in% 0L &
    table_df$stable %in% TRUE & is.finite(table_df[[criterion]])
  # A ordem do criterio e fixa. Se um reajuste falhar, ele deixa o
  # grupo elegivel antes de se montar a tabela final.
  ord <- order(table_df[[criterion]], table_df$id, na.last = TRUE)

  # Reajusta apenas candidatos admissiveis, sob o mesmo condicionamento.
  # Se o reajuste perder convergencia ou estabilidade, tenta o proximo.
  best_fit <- NULL
  if (isTRUE(refit_best)) {
    for (i in ord[table_df$eligible[ord]]) {
      spec <- specs[[table_df$id[i]]]
      candidate <- tryCatch(
        garma_fit(
          formula   = formula,
          data      = data,
          family    = family,
          ar_lags   = spec$ar_lags,
          ma_lags   = spec$ma_lags,
          condition = common_condition,
          hessian   = hessian,
          trace     = trace,
          ...
        ),
        error = function(e) e
      )
      if (inherits(candidate, "error")) {
        table_df$error[i] <- paste("Reajuste:", conditionMessage(candidate))
      } else if (!isTRUE(candidate$convergence == 0L) ||
                 !admissible_roots(candidate$roots) ||
                 !is.finite(as.numeric(logLik(candidate)))) {
        table_df$error[i] <- "Reajuste sem convergencia, raizes admissiveis ou logLik finita."
      } else {
        best_fit <- candidate
        break
      }
      table_df$eligible[i] <- FALSE
    }
    if (is.null(best_fit)) {
      warning("Nenhum candidato admissivel para o criterio ", criterion,
              ". Consulte a tabela de selecao.", call. = FALSE)
    }
  }

  # Preserva a ordem do criterio dentro de cada grupo.
  ok <- table_df$eligible[ord]
  table_df <- table_df[c(ord[ok], ord[!ok]), , drop = FALSE]
  rownames(table_df) <- NULL
  # Retorna tabela ranqueada, criterio utilizado, condition comum e melhor modelo.
  structure(
    list(
      table     = table_df,
      criterion = criterion,
      condition = common_condition,
      best      = best_fit
    ),
    class = "garma_select"
  )
}

# ------------------------------------------------------------------------------
# Metodo S3 print() para "garma_select": exibe o ranking dos modelos avaliados.
# ------------------------------------------------------------------------------
print.garma_select <- function(x, digits = 3L, ...) {
  # Informa o criterio usado e o periodo de condicionamento comum.
  cat("Selecao de ordem GARMA | Criterio:", x$criterion,
      "| condition comum =", x$condition, "\n\n")
  # Exibe a tabela de candidatos sem a coluna auxiliar 'id'.
  cols_show <- setdiff(names(x$table), "id")
  print(x$table[, cols_show, drop = FALSE], row.names = FALSE, digits = digits)
  invisible(x)
}
