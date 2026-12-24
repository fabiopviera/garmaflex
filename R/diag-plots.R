# R/diag-plots.R: testes exploratorios e graficos.

# ARQUIVO: plot_diagnostics.R
# Diagnósticos condicionais: uma única realização dos PIT para todos os gráficos.
# Os dados são retornados, de forma que nenhum gráfico dependa de estado global.

# Calcula diagnósticos a partir dos resíduos quantílicos ou Cox-Snell.
garma_diagnostics <- function(object, lags = c(5L, 10L, 15L, 20L),
                              lag.max = 20L, seed = NULL, plot = TRUE,
                              type = c("quantile", "cox-snell"),
                              which = c("series", "acf", "pacf", "histogram",
                                        "qq", "pit", "fitted", "acf-squared", "worm")) {
  # Verifica a classe e o tipo de resíduo antes de acessar os componentes.
  if (!inherits(object, "garmaflex")) stop("Expected a garmaflex fit.")
  # As referências normal e exponencial não são intercambiáveis.
  type <- match.arg(type)
  # Utiliza apenas a amostra efetiva.
  ix <- object$keep
  # Valida o tamanho suficiente para correlogramas.
  if (length(ix) < 3L) stop("At least three effective observations are required.")
  # Valida defasagens inteiras positivas, sem conversões silenciosas.
  if (!is.numeric(lag.max) || length(lag.max) != 1L || !is.finite(lag.max) || lag.max < 1 || lag.max != floor(lag.max)) stop("lag.max must be a positive integer.")
  # Uma lista vazia de lags é permitida para omitir testes.
  if (!is.numeric(lags) || any(!is.finite(lags) | lags < 1 | lags != floor(lags))) stop("lags must contain positive integers.")
  # Calcula um único conjunto de PIT aleatorizados (caso de massas pontuais).
  u <- residuals(object, type = "pit", seed = seed)[ix]
  # Registra probabilidades arredondadas para os extremos antes da transformação.
  clipped <- sum(u <= .Machine$double.eps | u >= 1 - .Machine$double.eps)
  # Evita infinitos apenas nas transformações de resíduos, não no gráfico PIT.
  safe <- pmin(pmax(u, .Machine$double.eps), 1 - .Machine$double.eps)
  # Seleciona a transformação com a referência correspondente.
  r <- if (type == "quantile") stats::qnorm(safe) else -log1p(-safe)
  # Calcula média e desvio padrão amostrais.
  m <- mean(r)
  # O desvio padrão zero impossibilita correlações e momentos padronizados.
  sd <- stats::sd(r)
  # Não produz correlogramas artificiais para resíduos constantes.
  if (!is.finite(sd) || sd <= 0) stop("Residuals are constant; correlation diagnostics are undefined.")
  # Calcula momentos centrais padronizados pela variância com divisor n.
  standardized <- (r - m) / sqrt(mean((r - m)^2))
  # Kurtosis não é excesso de curtose.
  moments <- c(mean = m, sd = sd, skewness = mean(standardized^3),
               kurtosis = mean(standardized^4))
  # Exponencial(1) possui assimetria 2 e curtose 9.
  reference <- if (type == "quantile") c(0, 1, 0, 3) else c(1, 1, 2, 9)
  # O ajuste de graus de liberdade é apenas referência aproximada para GARMA.
  fitdf <- length(object$ar_lags) + length(object$ma_lags)
  # Não calcula testes para defasagens cujo grau de liberdade é não positivo.
  valid <- sort(unique(lags[lags > fitdf & lags < length(r)]))
  # Função auxiliar para a tabela de Ljung-Box (resíduos e resíduos centrados ao quadrado).
  lb <- function(values, df) {
    # Produz tabela vazia com as mesmas colunas caso nenhum lag seja válido.
    out <- data.frame(lag = numeric(), statistic = numeric(), df = numeric(), p.value = numeric())
    # Cada linha corresponde a um teste distinto.
    for (L in valid) {
      # O ajuste para a série de quadrados é exploratório, sem desconto de AR/MA.
      tst <- stats::Box.test(values, lag = L, type = "Ljung-Box", fitdf = df)
      # Preserva as estatísticas e o p-valor assintótico.
      out <- rbind(out, data.frame(lag = L, statistic = unname(tst$statistic),
                                  df = unname(tst$parameter), p.value = tst$p.value))
    }
    # Devolve as linhas em ordem crescente de defasagem.
    out
  }
  # Limita os correlogramas ao comprimento da amostra efetiva.
  max_l <- min(as.integer(lag.max), length(r) - 1L)
  # Extrai os quantis teóricos para Q-Q e worm plot.
  prob <- stats::ppoints(length(r))
  # Para Cox-Snell, a referência é exponencial padrão.
  theo <- if (type == "quantile") stats::qnorm(prob) else stats::qexp(prob)
  # Ordena os resíduos e conserva os índices temporais correspondentes.
  ord <- order(r)
  # Guarda pares observados e esperados e os desvios do Q-Q.
  qq <- data.frame(theoretical = theo, observed = r[ord],
                   deviation = r[ord] - theo, index = ix[ord])
  # Calcula o histograma PIT com limites fixos e densidade, cuja referência é 1.
  pit_hist <- graphics::hist(u, breaks = seq(0, 1, by = 0.1), plot = FALSE)
  # Armazena todos os objetos para permitir extração independente de gráficos.
  out <- structure(list(type = type, ar_type = model_ar_type(object),
                        residuals = r, index = ix, pit = u,
                        fitted = fitted(object)[ix], moments = moments,
                        reference = stats::setNames(reference, names(moments)),
                        ljung_box = lb(r, fitdf), ljung_box_squared = lb((r - m)^2, 0L),
                        acf = stats::acf(r, lag.max = max_l, plot = FALSE),
                        pacf = stats::pacf(r, lag.max = max_l, plot = FALSE),
                        acf_squared = if (stats::sd((r-m)^2) > 0) stats::acf((r-m)^2, lag.max = max_l, plot = FALSE) else NULL,
                        qq = qq, pit_histogram = pit_hist, clipped = clipped,
                        fitdf = fitdf, seed = seed), class = "garma_diagnostics")
  # Avisa quando a avaliação da CDF atingiu a precisão de máquina.
  if (clipped > 0L) warning(clipped, " PIT value(s) clipped for residual transformations; inspect the fitted tails.", call. = FALSE)
  # Opcionalmente desenha todos os painéis, sem novo sorteio de PIT.
  if (isTRUE(plot)) graphics::plot(out, which = which)
  # Retorna de forma explícita os dados e os testes.
  out
}

# Extrai os dados usados nos painéis, inclusive os objetos acf e pacf.
garma_plot_data <- function(object, which = c("series", "acf", "pacf", "histogram",
                                              "qq", "pit", "fitted", "acf-squared",
                                              "worm", "half-normal")) {
  # Aceita um ajuste ou o objeto de diagnóstico previamente calculado.
  if (inherits(object, "garmaflex")) object <- garma_diagnostics(object, plot = FALSE)
  # Preserva a coerência dos PIT aleatorizados quando o objeto já foi calculado.
  if (!inherits(object, "garma_diagnostics")) stop("Expected a fit or diagnostics object.")
  # Permite extrair um painel de cada vez.
  which <- match.arg(which)
  # A distribuição meio-normal só se aplica ao valor absoluto dos quantílicos.
  if (which == "half-normal" && object$type != "quantile") stop("Half-normal requires quantile residuals.")
  # Devolve uma estrutura apropriada a cada painel.
  switch(which,
         series = data.frame(index = object$index, residual = object$residuals),
         acf = object$acf, pacf = object$pacf,
         histogram = graphics::hist(object$residuals, plot = FALSE),
         qq = object$qq, pit = object$pit_histogram,
         fitted = data.frame(fitted = object$fitted, residual = object$residuals),
         "acf-squared" = object$acf_squared,
         worm = object$qq,
         "half-normal" = data.frame(theoretical = stats::qnorm((1 + stats::ppoints(length(object$residuals))) / 2),
                                    observed = sort(abs(object$residuals))))
}

# Método S3 para painéis; a seleção não requer refazer o modelo.
plot.garma_diagnostics <- function(x, which = c("series", "acf", "pacf", "histogram",
                                                "qq", "pit", "fitted", "acf-squared", "worm"), ...) {
  # Valida os nomes de todos os painéis e permite selecionar vários.
  which <- match.arg(which, c("series", "acf", "pacf", "histogram", "qq", "pit",
                             "fitted", "acf-squared", "worm", "half-normal"), several.ok = TRUE)
  # Configura o painel apenas quando há mais de um gráfico.
  if (length(which) > 1L) {
    # Usa até três colunas e restaura os parâmetros originais ao terminar.
    old <- graphics::par(mfrow = c(ceiling(length(which)/3), min(3L, length(which))), mar = c(4, 4, 2.5, 1))
    # Evita que o diagnóstico modifique gráficos posteriores.
    on.exit(graphics::par(old), add = TRUE)
  }
  # Define o nível central esperado sob cada distribuição de referência.
  center <- x$reference[["mean"]]
  # Desenha a representação escolhida, utilizando exclusivamente os dados armazenados.
  for (panel in which) {
    # Recupera a estrutura necessária para este painel.
    d <- garma_plot_data(x, panel)
    # Série residual alinhada ao índice original.
    if (panel == "series") {
      graphics::plot(d$index, d$residual, type = "p", pch = 16, cex = 0.65, xlab = "Time index", ylab = "Residual", main = "Residual series", ...)
      graphics::abline(h = center, lty = 2)
    # Correlogramas levam consigo os limites de referência aproximados do R.
    } else if (panel %in% c("acf", "pacf", "acf-squared")) {
      if (is.null(d)) { graphics::plot.new(); graphics::title("Undefined ACF") }
      else graphics::plot(d, main = switch(panel, acf = "Residual ACF", pacf = "Residual PACF", "acf-squared" = "Squared centered residual ACF"), ...)
    # Histograma dos resíduos escolhido contra densidade teórica adequada.
    } else if (panel == "histogram") {
      graphics::plot(d, freq = FALSE, col = "grey85", main = "Residual distribution", xlab = "Residual", ...)
      grid <- seq(min(x$residuals), max(x$residuals), length.out = 200L)
      graphics::lines(grid, if (x$type == "quantile") stats::dnorm(grid) else stats::dexp(grid), col = "steelblue", lwd = 2)
    # Q-Q normal, exponencial ou meio-normal.
    } else if (panel %in% c("qq", "half-normal")) {
      graphics::plot(d$theoretical, d$observed, pch = 16, cex = 0.65, xlab = "Theoretical quantiles", ylab = "Observed quantiles", main = if (panel == "half-normal") "Half-normal Q-Q" else if (x$type == "quantile") "Normal Q-Q" else "Exponential Q-Q", ...)
      graphics::abline(0, 1, col = "steelblue", lty = 2)
    # PIT uniforme sem recorte das probabilidades.
    } else if (panel == "pit") {
      graphics::plot(d, freq = FALSE, ylim = c(0, max(1.1, d$density)), col = "grey85", xlab = "PIT", main = "PIT histogram", ...)
      graphics::abline(h = 1, col = "steelblue", lwd = 2)
    # Dispersão residual versus parâmetro principal, que não é necessariamente a média.
    } else if (panel == "fitted") {
      graphics::plot(d$fitted, d$residual, pch = 16, cex = 0.65, xlab = "Fitted mu", ylab = "Residual", main = "Residuals vs fitted", ...)
      graphics::abline(h = center, col = "steelblue", lty = 2)
    # Q-Q detrendido; sem bandas de referência não se trata de teste formal.
    } else if (panel == "worm") {
      graphics::plot(d$theoretical, d$deviation, pch = 16, cex = 0.65, xlab = "Theoretical quantiles", ylab = "Observed - theoretical", main = "Detrended Q-Q", ...)
      graphics::abline(h = 0, col = "steelblue", lty = 2)
    }
  }
  # Permite reutilização do objeto após o gráfico.
  invisible(x)
}

# Atalho para gráficos diagnósticos diretamente do ajuste.
plot_diagnostics <- function(object, ..., type = c("quantile", "cox-snell"), seed = NULL,
                             lag.max = 20L) {
  # Reutiliza o diagnóstico quando já calculado para não sortear outro PIT.
  d <- if (inherits(object, "garma_diagnostics")) object else garma_diagnostics(object, type = match.arg(type), seed = seed, lag.max = lag.max, plot = FALSE)
  # Encaminha opções de seleção e estilo ao método gráfico.
  graphics::plot(d, ...)
  # Retorna os dados invisivelmente para aplicações interativas.
  invisible(d)
}

# Método padrão plot(fit) chama o mesmo diagnóstico.
plot.garmaflex <- function(x, ...) {
  # Encaminha o objeto e as opções de visualização.
  plot_diagnostics(x, ...)
}

# Função dedicada ao PIT, sem necessidade de calcular outros painéis.
garma_pit <- function(object, seed = NULL, plot = TRUE) {
  # Calcula probabilidades condicionais com aleatorização nas massas pontuais.
  values <- residuals(object, type = "pit", seed = seed)
  # Mantém a coluna dos índices efetivos no retorno.
  out <- data.frame(index = object$keep, pit = values[object$keep])
  # A densidade de referência uniforme vale um.
  if (isTRUE(plot)) {
    # Os limites de classe são idênticos em diferentes modelos.
    graphics::hist(out$pit, breaks = seq(0, 1, by = .1), probability = TRUE, col = "grey85", main = "PIT histogram", xlab = "PIT")
    # Acrescenta a referência uniforme.
    graphics::abline(h = 1, col = "steelblue", lwd = 2)
  }
  # Devolve probabilidades sem truncamento.
  out
}

# Imprime os momentos e resultados de autocorrelação de maneira compacta.
print.garma_diagnostics <- function(x, digits = 4L, ...) {
  # Identifica a escala do diagnóstico e os valores de referência.
  cat("Conditional residual diagnostics:", x$type, "\n")
  # Compara momentos observados com o modelo teórico.
  print(round(rbind(observed = x$moments, reference = x$reference), digits))
  # Os p-valores de Ljung-Box são aproximações exploratórias em modelos GARMA.
  cat("\nLjung-Box tests (approximate; dynamic df adjustment):\n")
  print(x$ljung_box, digits = digits, row.names = FALSE)
  # A dependência dos quadrados pode indicar dinâmica de dispersão não modelada.
  cat("\nLjung-Box tests of squared centered residuals (exploratory):\n")
  print(x$ljung_box_squared, digits = digits, row.names = FALSE)
  # Informa o número de PIT recortados somente para transformar resíduos.
  cat("\nPIT values clipped for transformations:", x$clipped, "\n")
  # Mantém o objeto para uso subsequente.
  invisible(x)
}
