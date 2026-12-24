# R/predictor-effects.R: efeitos suaves estimados.

# ARQUIVO: smooth_effects.R
# Extração da componente sistemática suave na escala do link.
# As bandas são pontuais, condicionais a sp e não representam a trajetória dinâmica total.

# Calcula uma tabela por termo, com intervalos quando a covariância foi aprovada.
smooth_effects <- function(object, term = NULL, newdata = NULL, level = 0.95,
                           method = c("selected", "hessian", "sandwich")) {
  # Exige um ajuste contendo metadados das bases centradas.
  if (!inherits(object, "garmaflex") || is.null(object$additive)) stop("The fitted model contains no smooth terms.")
  # Valida o nível nominal do intervalo.
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) stop("level must lie in (0, 1).")
  # Seleciona a matriz de covariância auditada.
  method <- match.arg(method)
  # Recupera o desenho armazenado.
  design <- object$additive
  # Extrai os rótulos oficiais das bases.
  labels <- vapply(design$smooths, function(sm) sm$object$label, character(1L))
  # Permite selecionar termos pelo nome ou por posição.
  if (is.null(term)) term <- labels
  # Rejeita nomes desconhecidos, coerção ambígua e índices fora do intervalo.
  if (is.numeric(term)) {
    if (any(!is.finite(term) | term != floor(term) | term < 1 | term > length(labels))) stop("Invalid smooth index.")
    term <- labels[term]
  }
  # Valida todos os rótulos solicitados.
  if (!all(term %in% labels)) stop("Unknown smooth term.")
  # Matriz de covariância completa inclui coeficientes AR, MA e parâmetros extras.
  V <- vcov(object, method = method)
  # Multiplicador normal para intervalo pontual.
  z <- stats::qnorm((1 + level)/2)
  # Usa os dados originais por padrão, ou os novos dados para avaliar os mesmos nós.
  if (is.null(newdata)) newdata <- design$data
  # Constrói um data.frame para cada termo, sem reestimar a base.
  rows <- lapply(match(term, labels), function(j) {
    # Recupera a base e as posições de seus coeficientes.
    sm <- design$smooths[[j]]
    # Avalia a base centrada nas linhas solicitadas.
    B <- mgcv::PredictMat(sm$object, newdata)
    # Confere o comprimento e a finitude.
    if (ncol(B) != length(sm$index) || any(!is.finite(B))) stop("Invalid smooth prediction matrix.")
    # Recupera o vetor da covariável numérica.
    x <- newdata[[sm$object$term]]
    # Calcula a contribuição aditiva isolada.
    estimate <- drop(B %*% object$beta[sm$index])
    # Seleciona somente a submatriz de coeficientes deste termo.
    sub <- V[sm$index, sm$index, drop = FALSE]
    # Não utiliza módulo ou pseudoinversa para obter erros-padrão.
    variance <- if (all(is.finite(sub))) rowSums((B %*% sub) * B) else rep(NA_real_, nrow(B))
    # Pequenos negativos por arredondamento podem ser tratados como zero.
    variance[is.finite(variance) & variance < 0 & variance > -1e-10] <- 0
    # Variâncias substantivamente negativas permanecem indisponíveis.
    variance[is.finite(variance) & variance < 0] <- NA_real_
    # Converte variância em erro-padrão condicional.
    se <- sqrt(variance)
    # Monta a tabela sem eliminar a correspondência com as linhas originais.
    data.frame(term = labels[j], x = x, estimate = estimate, se = se,
               lower = estimate - z * se, upper = estimate + z * se,
               row = seq_along(x))
  })
  # Identifica a escala e o tipo de intervalo nos atributos.
  out <- do.call(rbind, rows)
  # O usuário pode consultar esses atributos ao exportar os dados.
  attr(out, "level") <- level
  # A estimativa está na escala do preditor sistemático b_t.
  attr(out, "scale") <- "link"
  # Retorna a tabela longa, conveniente para ggplot2 ou gráficos base.
  out
}

# Resume quantidade de coeficientes, penalidades e graus efetivos por termo.
smooth_summary <- function(object) {
  # Modelos paramétricos não contêm uma tabela de smooths.
  if (is.null(object$additive)) return(data.frame())
  # Usa a inversa da curvatura confirmada, independentemente da seleção de vcov.
  Hinv <- object$inference$matrices$hessian
  # O EDF local deriva da influência sobre o escore não penalizado.
  influence <- if (!is.null(Hinv)) diag(length(coef(object))) - Hinv %*% object$penalty_matrix else NULL
  # Produz uma linha por base suave.
  do.call(rbind, lapply(object$additive$smooths, function(sm) {
    # Traço do bloco associado ao termo suave (aproximado).
    edf <- if (is.null(influence)) NA_real_ else sum(diag(influence)[sm$index])
    # Evita apresentar valores locais implausíveis como graus de liberdade válidos.
    if (is.finite(edf) && (edf < 0 || edf > length(sm$index) + 1e-6)) edf <- NA_real_
    # Registra valores fixados de suavização, um por matriz de penalidade.
    data.frame(term = sm$object$label, basis_dimension = length(sm$index),
               edf = edf, sp = paste(object$additive$sp[sm$penalty_index], collapse = ", "))
  }))
}

# Desenha efeitos aditivos em gráficos separados; retorna a mesma tabela.
plot_smooth <- function(object, term = NULL, newdata = NULL, level = .95,
                        method = c("selected", "hessian", "sandwich"), ...) {
  # Reutiliza a função de extração, que verifica as matrizes de covariância.
  d <- smooth_effects(object, term, newdata, level, method)
  # Separa os termos, sem misturar covariáveis diferentes.
  for (nm in unique(d$term)) {
    # Ordena pelo eixo da covariável para linhas e polígonos coerentes.
    a <- d[d$term == nm, ]
    # Mantém a ordem de x no desenho.
    a <- a[order(a$x), ]
    # Define limites incluindo intervalos disponíveis.
    ylim <- range(a$estimate, a$lower, a$upper, na.rm = TRUE)
    # Abre o gráfico com rótulo explícito da escala.
    graphics::plot(a$x, a$estimate, type = "n", ylim = ylim, xlab = nm, ylab = "Smooth effect (link scale)", main = nm, ...)
    # Desenha banda pontual somente quando toda a matriz é válida.
    if (all(is.finite(a$lower)) && all(is.finite(a$upper))) {
      graphics::polygon(c(a$x, rev(a$x)), c(a$lower, rev(a$upper)), col = "grey85", border = NA)
    }
    # Inclui a referência de efeito igual a zero.
    graphics::abline(h = 0, lty = 2, col = "grey40")
    # Sobrepõe a estimativa central.
    graphics::lines(a$x, a$estimate, col = "steelblue", lwd = 2)
  }
  # Devolve os dados usados no gráfico, inclusive intervalos.
  invisible(d)
}
