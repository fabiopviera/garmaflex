# R/diag-centiles.R: centis condicionais.

# ------------------------------------------------------------------------------
# Funcao exportada: garma_centiles()
# Calcula curvas de centis condicionais ao longo do tempo (ex.: 5%, 25%, 50%,
# 75%, 95%) usando a funcao quantilica 'q' da familia ajustada e mede a
# calibracao empirica (% de observacoes reais abaixo de cada curva).
# ------------------------------------------------------------------------------
garma_centiles <- function(object,
                           cent = c(5, 25, 50, 75, 95),
                           plot = TRUE,
                           xlab = "Time index (t)",
                           ylab = "Response (y)",
                           main = NULL,
                           ...) {
  # Valida que 'object' e um modelo ajustado da classe "garmaflex".
  if (!inherits(object, "garmaflex")) {
    stop("object must be a model fitted by garma_fit().")
  }
  # Verifica se a familia possui funcao quantilica q disponivel.
  qfun <- object$family$q
  if (!is.function(qfun)) {
    stop("The family ", object$family$id, " does not provide a quantile function 'q'. ",
         "Provide 'q' in garma_family() or distribution$q.")
  }
  # Valida que 'cent' contem percentuais estritamente entre 0 e 100.
  if (!is.numeric(cent) || length(cent) == 0L || any(!is.finite(cent) | cent <= 0 | cent >= 100)) {
    stop("cent must contain numeric values strictly between 0 and 100.")
  }
  # Ordena os percentuais solicitados e remove eventuais duplicatas.
  cent <- sort(unique(cent))

  # Recupera os indices efetivos 'keep', a serie observada e os parametros estimados.
  ix <- object$keep
  y_obs <- object$response[ix]
  mu_hat <- object$state$mu[ix]
  extra <- extra_at(object$state$extra, ix)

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
      q_vals <- vapply(seq_along(mu_hat), function(i) {
        valor <- do.call(qfun, c(list(prob_j, mu = mu_hat[i]), extra_at(extra, i)))
        if (!is.numeric(valor) || length(valor) != 1L)
          stop("q must return one numeric quantile per observation.")
        valor
      }, numeric(1))
    }
    if (!is.numeric(q_vals) || any(!is.finite(q_vals)))
      stop("q returned an invalid centile for C", cent[j], ".")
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
      paste("Conditional centile curves -", object$family$id)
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
