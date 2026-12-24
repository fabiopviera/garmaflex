# R/methods-summary.R: summary() e metodos print().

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
  # Coeficientes individuais da base não representam testes do efeito suave.
  if (!is.null(object$additive)) {
    # Omite estatísticas de Wald para componentes artificiais da base.
    ii <- unlist(lapply(object$additive$smooths, function(sm) sm$index))
    # Mantém os coeficientes e seus erros-padrão para auditoria.
    z[ii] <- pval[ii] <- NA_real_
  }
  # Para UO_B, apresenta tambem inferencia de alpha na escala natural.
  # O estimador livre e a = log(alpha); Var(alpha_hat) ~ alpha_hat^2 Var(a_hat).
  # Construi IC de Wald na escala de a e transforma monotonamente por exp().
  # A matriz vcov permanece na escala original da otimizacao.
  extra_inference <- NULL
  if (identical(object$family$id, "UO_B") &&
      "link:alpha" %in% names(estimate) &&
      !is.null(object$state$extra$alpha)) {
    a <- unname(estimate["link:alpha"])
    a_se <- unname(se["link:alpha"])
    alpha <- unname(object$state$extra$alpha)
    z95 <- stats::qnorm(0.975)
    extra_inference <- matrix(
      c(alpha, alpha * a_se, exp(a - z95 * a_se), exp(a + z95 * a_se)),
      nrow = 1L,
      dimnames = list("alpha", c("Estimate", "Std. Error", "95% Lower", "95% Upper"))
    )
  }
  # Extrai o objeto logLik (com df e nobs embutidos).
  ll <- logLik(object)

  # Monta o objeto de resumo estruturado da classe "summary.garmaflex".
  structure(
    list(
      call         = object$call,
      family       = object$family$id,
      ar_lags      = object$ar_lags,
      ar_type      = model_ar_type(object),
      ma_lags      = object$ma_lags,
      ma_init      = object$ma_init,
      ma_scale     = object$ma_scale,
      coefficients = cbind(
        Estimate     = estimate,
        `Std. Error` = se,
        `z value`    = z,
        `Pr(>|z|)`   = pval
      ),
      extra        = object$state$extra[setdiff(names(object$state$extra), names(object$param_terms))],
      param_formula = lapply(object$param_terms, function(p) p$formula),
      extra_inference = extra_inference,
      logLik       = ll,
      aic          = stats::AIC(ll),
      edf          = attr(ll, "df"),
      ncoef        = length(estimate),
      penalty      = object$penalty_value,
      penalized_logLik = object$penalized_log_likelihood,
      smooth       = smooth_summary(object),
      optimizer    = object$optimizer,
      optim_method = object$optim_method,
      # A correção clássica AICc não é aplicada aos modelos penalizados.
      aicc         = if (!isTRUE(object$inference$penalized) && nobs(object) > length(estimate) + 1) stats::AIC(ll) + 2 * length(estimate) * (length(estimate)+1)/(nobs(object)-length(estimate)-1) else NA_real_,
      bic          = stats::BIC(ll),
      nobs         = nobs(object),
      condition    = object$condition,
      convergence  = object$convergence,
      message      = object$message,
      iterations   = object$iterations,
      evaluations  = object$evaluations,
      roots        = object$roots,
      inference    = object$inference,
      max_score    = object$max_score,
      gradient     = object$gradient,
      gradient_use = object$gradient_use,
      starts       = object$starts,
      updated      = isTRUE(object$updated),
      n_series     = length(object$response)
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
  cat("Conditional GARMA | Family:", x$family, "| effective n =", x$nobs)
  # Se houve periodo de condicionamento inicial, mostra o valor m.
  if (!is.null(x$condition) && x$condition > 0L) {
    cat(" (conditional on the first", x$condition, "observations)")
  }
  cat("\n")

  # Exibe a especificacao dinamica (lags AR, lags MA e convencao MA).
  ar_txt <- if (length(x$ar_lags) > 0L) paste(x$ar_lags, collapse = ", ") else "none"
  ma_txt <- if (length(x$ma_lags) > 0L) paste(x$ma_lags, collapse = ", ") else "none"
  if (isTRUE(x$updated)) {
    print_update_note(x$nobs + x$condition, x$n_series)
  }
  cat("AR lags:", ar_txt, "| MA lags:", ma_txt, "\n")
  # Informa a regra AR, inclusive nos resumos salvos de versoes anteriores.
  cat("AR specification:", model_ar_type(x), "\n")
  # Quando ha termos MA, informa a inicializacao e a escala utilizadas.
  if (length(x$ma_lags) > 0L && !is.null(x$ma_init) && !is.null(x$ma_scale)) {
    cat("MA specification: ma_init =", x$ma_init, "| ma_scale =", x$ma_scale, "\n")
  }
  cat("\n")

  # Imprime a tabela classica de coeficientes com estrelas de significancia.
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "NA")

  # Se existirem parametros auxiliares (ex.: sigma, phi, nu), mostra-os na escala natural.
  print_parameter_formulas(x$param_formula)
  if (length(x$extra) > 0L) {
    cat("\nAuxiliary parameters (distribution scale):\n")
    # Em B, se disponivel, exibe erro-padrao delta e IC log-Wald de alpha.
    if (!is.null(x$extra_inference)) {
      print(x$extra_inference, digits = digits)
      cat("Standard error: delta method; 95% CI: log-scale Wald interval.\n")
    } else {
      print(round(unlist(x$extra), digits = digits))
    }
  }

  # Resume os termos suaves e o ajuste penalizado sem p-valores artificiais.
  if (nrow(x$smooth)) {
    cat("\nSmooth terms (fixed smoothing parameters; approximate EDF):\n")
    print(x$smooth, row.names = FALSE, digits = digits)
  }
  # Informa a dimensão do vetor e os graus de liberdade efetivos.
  cat("\nCoefficients:", x$ncoef, "| Effective degrees of freedom:", format(x$edf, digits = digits), "\n")
  # AIC/BIC de verossimilhança penalizada são aproximações condicionais a sp.
  if (isTRUE(x$inference$penalized)) {
    cat("Penalized log-likelihood:", format(x$penalized_logLik, digits = digits), "| Penalty:", format(x$penalty, digits = digits), "\n")
    cat("AIC/BIC use approximate local EDF; smoothing parameters are fixed.\n")
    cat("Covariance: inverse penalized curvature or sandwich, conditional on fixed sp.\n")
  } else if (is.finite(x$aicc)) cat("AICc:", format(x$aicc, digits = digits), "\n")
  # Identifica o algoritmo efetivamente executado.
  cat("Optimizer:", x$optimizer, "| Method:", x$optim_method, "\n")
  if (!is.null(x$gradient_use) && x$gradient_use[["calls"]] > 0L) {
    cat("Gradient:", x$gradient, "| numerical fallback in",
        x$gradient_use[["fallback"]], "of", x$gradient_use[["calls"]], "evaluations\n")
  }
  if (!is.null(x$starts)) {
    cat("Starting points:", nrow(x$starts), "| selected:", which(x$starts$selected), "\n")
  }
  # Exibe log-verossimilhanca, AIC, BIC e codigo de convergencia do otimizador.
  cat(
    "\nLog-likelihood =", format(x$logLik[1L], digits = digits),
    "| AIC =", format(x$aic, digits = digits),
    "| BIC =", format(x$bic, digits = digits), "\n"
  )
  cat("Optimizer code =", x$convergence)
  # Se houver iteracoes registradas, exibe na mesma linha.
  if (length(x$iterations) > 0L && !is.na(x$iterations)) {
    cat(" | Iterations =", x$iterations)
  }
  cat("\n")
  # Se o otimizador retornou mensagem textual nao vazia, exibe-a.
  if (length(x$message) > 0L && nzchar(x$message)) {
    cat("Message:", x$message, "\n")
  }

  # Exibe o modulo minimo das raizes AR e MA para verificacao de estabilidade/invertibilidade.
  if (!is.null(x$roots)) {
    # Mostra o menor modulo das raizes do polinomio AR (estacionariedade exige > 1).
    if (length(x$roots$ar) > 0L) {
      cat("Minimum AR root modulus:", format(min(Mod(x$roots$ar)), digits = digits), "\n")
    }
    # Mostra o menor modulo das raizes do polinomio MA (invertibilidade exige > 1).
    if (length(x$roots$ma) > 0L) {
      cat("Minimum MA root modulus:", format(min(Mod(x$roots$ma)), digits = digits), "\n")
    }
  }

  # Exibe os diagnosticos de qualidade da inferencia (escore, Hessiana e condicionamento).
  if (!is.null(x$inference)) {
    diagnostics <- x$inference
    cat("Covariance =", diagnostics$method, "|", diagnostics$status, "\n")
    # Sem Hessiana, usa o escore calculado ao final do ajuste.
    final <- if (is.finite(diagnostics$max_score)) diagnostics$max_score else x$max_score
    if (is.null(final)) final <- NA_real_
    cat("Maximum normalized score =", format(final, digits = digits), "\n")
    # Se a Hessiana foi avaliada, mostra seu status, numero de condicao e discrepancia.
    if (!is.null(diagnostics$hessian)) {
      cat(
        "Hessian =", diagnostics$hessian$status,
        "| scaled condition number =", format(diagnostics$hessian$condition, digits = digits),
        "| step discrepancy =",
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
  cat("Conditional GARMA | Family:", x$family$id, "\n")
  # Mostra as defasagens AR e MA configuradas.
  cat("AR lags:", if (length(x$ar_lags) > 0L) x$ar_lags else "none", "\n")
  cat("MA lags:", if (length(x$ma_lags) > 0L) x$ma_lags else "none", "\n")
  # Mostra se a observacao transformada foi centrada pelo preditor sistematico.
  cat("AR specification:", model_ar_type(x), "\n")
  # Mostra o tamanho da amostra efetiva usada na verossimilhanca.
  cat("Observations in likelihood:", x$nobs, "\n")
  if (isTRUE(x$updated)) {
    print_update_note(x$nobs + x$condition, length(x$response))
  }
  cat("\n")
  # Imprime o vetor de coeficientes estimados.
  print(coef(x))
  # Se houver parametros auxiliares, imprime-os tambem na escala natural.
  print_parameter_formulas(lapply(x$param_terms, function(p) p$formula))
  constant <- x$state$extra[setdiff(names(x$state$extra), names(x$param_terms))]
  if (length(constant) > 0L) {
    cat("\nAuxiliary parameters on distribution scale:\n")
    print(unlist(constant))
  }
  # Exibe a log-verossimilhanca maxima e o status de convergencia.
  cat("\nLog-likelihood:", as.numeric(logLik(x)), "\n")
  cat("Convergence (", x$optimizer, "): ", x$convergence, " ", x$message, "\n", sep = "")
  # Retorna o proprio objeto ajustado de forma invisivel.
  invisible(x)
}

# Depois de garma_update(), a serie e maior do que a usada na estimacao.
print_update_note <- function(n_fit, n_series) {
  cat("Updated state: series of ", n_series, " observations, ", n_series - n_fit,
      " added after estimation; forecasts start at t = ", n_series, ".\n",
      "Coefficients, standard errors, log-likelihood and AIC/BIC refer to the ",
      "first ", n_fit, " observations.\n", sep = "")
}

# Parametros com regressores: os coeficientes estao na tabela, na escala do link.
print_parameter_formulas <- function(formulas) {
  if (!length(formulas)) return(invisible(NULL))
  cat("\nParameters with regressors (coefficients on the link scale):\n")
  for (nm in names(formulas)) {
    cat("  ", nm, " ", paste(deparse(formulas[[nm]]), collapse = " "), "\n", sep = "")
  }
}
