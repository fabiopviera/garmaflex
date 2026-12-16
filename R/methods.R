# ==============================================================================
# ARQUIVO: R/methods.R
# OBJETIVO: Implementar todos os metodos S3 padrao do R para objetos da classe
#           "garmaflex": coef(), vcov(), summary(), print(), nobs(), logLik(),
#           fitted(), formula() e model.matrix() (alem de habilitar AIC/BIC).
# ==============================================================================

# ------------------------------------------------------------------------------
# Metodo S3 coef(): extrai o vetor de parametros estimados na escala do modelo
# (coeficientes de regressao beta, termos AR, termos MA e links auxiliares).
# ------------------------------------------------------------------------------
coef.garmaflex <- function(object, ...) {
  # Retorna diretamente o vetor nomeado de estimativas pontuais.
  object$coefficients
}

# ------------------------------------------------------------------------------
# Metodo S3 vcov(): extrai a matriz de covariancia assintotica dos parametros.
# Permite alternar entre a matriz selecionada no ajuste ("selected") ou
# inspecionar explicitamente "hessian", "opg" ou "sandwich".
# ------------------------------------------------------------------------------
vcov.garmaflex <- function(object, ..., method = c("selected", "hessian", "opg", "sandwich")) {
  # Valida o argumento 'method' entre as quatro opcoes suportadas.
  method <- match.arg(method)
  # Se pediu a matriz ja escolhida durante o ajuste, devolve-a imediatamente.
  if (identical(method, "selected")) {
    # Retorna a matriz de covariancia armazenada no objeto.
    return(object$covariance)
  }
  # Garante que o objeto contem a estrutura detalhada de inferencia.
  if (is.null(object$inference)) {
    # Orienta o usuario a reajustar o modelo com hessian = TRUE.
    stop("Reajuste o modelo com hessian = TRUE para consultar matrizes de covariancia.")
  }
  # Busca a matriz solicitada ("hessian", "opg" ou "sandwich").
  result <- object$inference$matrices[[method]]
  # Se a matriz solicitada foi calculada com sucesso, retorna-a.
  if (!is.null(result)) {
    # Devolve a matriz k x k devidamente nomeada.
    return(result)
  }
  # Caso contrario, emite aviso claro e devolve uma matriz de NAs com mesmas dimensoes.
  warning("Covariancia '", method, "' indisponivel. Consulte summary(object).", call. = FALSE)
  object$covariance * NA_real_
}

# ------------------------------------------------------------------------------
# Metodo S3 nobs(): retorna o numero de observacoes efetivas utilizadas na
# log-verossimilhanca condicional (n_total - condition).
# ------------------------------------------------------------------------------
nobs.garmaflex <- function(object, ...) {
  # Retorna o tamanho da amostra efetiva 'keep'.
  object$nobs
}

# ------------------------------------------------------------------------------
# Metodo S3 logLik(): retorna a log-verossimilhanca condicional maxima com os
# atributos 'df' (numero de parametros livres) e 'nobs' (amostra efetiva),
# fazendo com que AIC(fit) e BIC(fit) funcionem automaticamente no R.
# ------------------------------------------------------------------------------
logLik.garmaflex <- function(object, ...) {
  # Constroi objeto oficial da classe "logLik" do pacote stats.
  structure(
    object$log_likelihood,
    df    = length(coef(object)),
    nobs  = nobs(object),
    class = "logLik"
  )
}

# ------------------------------------------------------------------------------
# Metodo S3 fitted(): extrai os valores ajustados dentro da amostra.
#   - type = "mu"    : media/parametro dinamico na escala natural g^{-1}(eta_t);
#   - type = "link"  : preditor linear eta_t;
#   - type = "median": mediana condicional (para familias que definem median,
#                      como DLS() e KUM_Q(tau = 0.5)).
# Observacao: os primeiros 'condition' indices retornam NA, alinhando
#             fitted(fit) exatamente com residuals(fit).
# ------------------------------------------------------------------------------
fitted.garmaflex <- function(object, type = c("mu", "link", "median"), ...) {
  # Valida o tipo de valor ajustado solicitado.
  type <- match.arg(type)
  # Caso 1: usuario pediu a mediana condicional.
  if (identical(type, "median")) {
    # Verifica se a familia ajustada possui funcao de mediana definida.
    if (!is.function(object$family$median)) {
      # Informa claramente quando a familia nao implementa mediana analitica.
      stop("Mediana condicional disponivel apenas para familias que definem 'median' (ex.: DLS, KUM_Q(tau = 0.5)).")
    }
    # Avalia a mediana condicional preservando os NAs do trecho condicionado.
    out <- rep(NA_real_, length(object$state$mu))
    # Identifica os indices efetivos nao nulos.
    ok <- !is.na(object$state$mu)
    # Aplica a funcao de mediana da familia apenas nos indices efetivos.
    out[ok] <- object$family$median(object$state$mu[ok])
    # Retorna o vetor de medianas ajustadas.
    return(out)
  }
  # Caso 2: retorna mu_t (escala da resposta) ou eta_t (escala do link).
  if (identical(type, "mu")) object$state$mu else object$state$eta
}

# ------------------------------------------------------------------------------
# Metodo S3 formula(): extrai a formula utilizada no ajuste do modelo.
# ------------------------------------------------------------------------------
formula.garmaflex <- function(x, ...) {
  # Recupera a formula da chamada original armazenada no objeto.
  stats::formula(x$call)
}

# ------------------------------------------------------------------------------
# Metodo S3 model.matrix(): retorna a matriz de regressao X do treino.
# ------------------------------------------------------------------------------
model.matrix.garmaflex <- function(object, ...) {
  # Verifica se a matriz de desenho foi armazenada durante o ajuste.
  if (is.null(object$training_design$x)) {
    # Interrompe se o objeto foi criado sem guardar o desenho de treino.
    stop("Matriz de desenho nao disponivel neste objeto.")
  }
  # Retorna a matriz X completa (n x p).
  object$training_design$x
}

# ------------------------------------------------------------------------------
# Metodo S3 summary(): monta a tabela de inferencia assintotica (estimativa,
# erro-padrao, estatistica z e p-valor bilateral), criterios de informacao
# (AIC e BIC), raizes AR/MA e diagnosticos numericos.
# ------------------------------------------------------------------------------
summary.garmaflex <- function(object, ...) {
  # Extrai o vetor de estimativas pontuais.
  estimate <- coef(object)
  # Calcula os erros-padrao a partir da diagonal da matriz de covariancia ativa.
  se <- sqrt(diag(vcov(object)))
  # Calcula as estatisticas assintoticas de Wald z = estimativa / erro-padrao.
  z <- estimate / se
  # Calcula os p-valores bilaterais sob a aproximacao normal padrao.
  pval <- 2 * stats::pnorm(-abs(z))
  # Extrai o objeto logLik (com df e nobs embutidos).
  ll <- logLik(object)

  # Monta o objeto de resumo estruturado da classe "summary.garmaflex".
  structure(
    list(
      call         = object$call,
      family       = object$family$id,
      ar_lags      = object$ar_lags,
      ma_lags      = object$ma_lags,
      ma_init      = object$ma_init,
      ma_scale     = object$ma_scale,
      coefficients = cbind(
        Estimate     = estimate,
        `Std. Error` = se,
        `z value`    = z,
        `Pr(>|z|)`   = pval
      ),
      extra        = object$state$extra,
      logLik       = ll,
      aic          = stats::AIC(ll),
      bic          = stats::BIC(ll),
      nobs         = nobs(object),
      condition    = object$condition,
      convergence  = object$convergence,
      message      = object$message,
      iterations   = object$iterations,
      evaluations  = object$evaluations,
      roots        = object$roots,
      inference    = object$inference
    ),
    class = "summary.garmaflex"
  )
}

# ------------------------------------------------------------------------------
# Metodo S3 print() para objetos "summary.garmaflex": exibe o relatorio completo
# de estimacao, ajustes de informacao, raizes polinomiais e auditoria.
# ------------------------------------------------------------------------------
print.summary.garmaflex <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  # Cabecalho principal com familia, tamanho efetivo e condicionamento.
  cat("GARMA condicional | Familia:", x$family, "| n efetivo =", x$nobs)
  # Se houve periodo de condicionamento inicial, mostra o valor m.
  if (!is.null(x$condition) && x$condition > 0L) {
    cat(" (condicionado nos primeiros", x$condition, "instantes)")
  }
  cat("\n")

  # Exibe a especificacao dinamica (lags AR, lags MA e convencao MA).
  ar_txt <- if (length(x$ar_lags) > 0L) paste(x$ar_lags, collapse = ", ") else "nenhuma"
  ma_txt <- if (length(x$ma_lags) > 0L) paste(x$ma_lags, collapse = ", ") else "nenhuma"
  cat("Defasagens AR:", ar_txt, "| Defasagens MA:", ma_txt, "\n")
  # Quando ha termos MA, informa a inicializacao e a escala utilizadas.
  if (length(x$ma_lags) > 0L && !is.null(x$ma_init) && !is.null(x$ma_scale)) {
    cat("Especificacao MA: ma_init =", x$ma_init, "| ma_scale =", x$ma_scale, "\n")
  }
  cat("\n")

  # Imprime a tabela classica de coeficientes com estrelas de significancia.
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "NA")

  # Se existirem parametros auxiliares (ex.: sigma, phi, nu), mostra-os na escala natural.
  if (length(x$extra) > 0L) {
    cat("\nParametros auxiliares (escala da distribuicao):\n")
    print(round(unlist(x$extra), digits = digits))
  }

  # Exibe log-verossimilhanca, AIC, BIC e codigo de convergencia do otimizador.
  cat(
    "\nLog-verossimilhanca =", format(x$logLik[1L], digits = digits),
    "| AIC =", format(x$aic, digits = digits),
    "| BIC =", format(x$bic, digits = digits), "\n"
  )
  cat("Codigo do otimizador =", x$convergence)
  # Se houver iteracoes registradas, exibe na mesma linha.
  if (length(x$iterations) > 0L && !is.na(x$iterations)) {
    cat(" | Iteracoes =", x$iterations)
  }
  cat("\n")
  # Se o otimizador retornou mensagem textual nao vazia, exibe-a.
  if (length(x$message) > 0L && nzchar(x$message)) {
    cat("Mensagem:", x$message, "\n")
  }

  # Exibe o modulo minimo das raizes AR e MA para verificacao de estabilidade/invertibilidade.
  if (!is.null(x$roots)) {
    # Mostra o menor modulo das raizes do polinomio AR (estacionariedade exige > 1).
    if (length(x$roots$ar) > 0L) {
      cat("Menor modulo das raizes AR:", format(min(Mod(x$roots$ar)), digits = digits), "\n")
    }
    # Mostra o menor modulo das raizes do polinomio MA (invertibilidade exige > 1).
    if (length(x$roots$ma) > 0L) {
      cat("Menor modulo das raizes MA:", format(min(Mod(x$roots$ma)), digits = digits), "\n")
    }
  }

  # Exibe os diagnosticos de qualidade da inferencia (escore, Hessiana e condicionamento).
  if (!is.null(x$inference)) {
    diagnostics <- x$inference
    cat("Covariancia =", diagnostics$method, "|", diagnostics$status, "\n")
    cat("Maior escore normalizado =", format(diagnostics$max_score, digits = digits), "\n")
    # Se a Hessiana foi avaliada, mostra seu status, numero de condicao e discrepancia.
    if (!is.null(diagnostics$hessian)) {
      cat(
        "Hessiana =", diagnostics$hessian$status,
        "| condicao apos reescala =", format(diagnostics$hessian$condition, digits = digits),
        "| discrepancia entre passos =",
        format(diagnostics$hessian_step_discrepancy, digits = digits), "\n"
      )
    }
    # Se houver avisos especificos da inferencia, imprime cada um.
    if (length(diagnostics$diagnostics) > 0L) {
      cat(paste(diagnostics$diagnostics, collapse = "\n"), "\n")
    }
  }
  # Retorna o objeto de resumo de forma invisivel (padrao R).
  invisible(x)
}

# ------------------------------------------------------------------------------
# Metodo S3 print() para objetos "garmaflex": visao rapida e concisa do ajuste.
# ------------------------------------------------------------------------------
print.garmaflex <- function(x, ...) {
  # Cabecalho resumido identificando o modelo e a familia.
  cat("GARMA condicional | Familia:", x$family$id, "\n")
  # Mostra as defasagens AR e MA configuradas.
  cat("Defasagens AR:", if (length(x$ar_lags) > 0L) x$ar_lags else "nenhuma", "\n")
  cat("Defasagens MA:", if (length(x$ma_lags) > 0L) x$ma_lags else "nenhuma", "\n")
  # Mostra o tamanho da amostra efetiva usada na verossimilhanca.
  cat("Observacoes na verossimilhanca:", x$nobs, "\n\n")
  # Imprime o vetor de coeficientes estimados.
  print(coef(x))
  # Se houver parametros auxiliares, imprime-os tambem na escala natural.
  if (length(x$state$extra) > 0L) {
    cat("\nParametros auxiliares na escala da distribuicao:\n")
    print(unlist(x$state$extra))
  }
  # Exibe a log-verossimilhanca maxima e o status de convergencia.
  cat("\nLog-verossimilhanca:", as.numeric(logLik(x)), "\n")
  cat("Convergencia (", x$optimizer, "): ", x$convergence, " ", x$message, "\n", sep = "")
  # Retorna o proprio objeto ajustado de forma invisivel.
  invisible(x)
}
