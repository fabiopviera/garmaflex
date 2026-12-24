# R/methods-basic.R: metodos S3 basicos.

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
    stop("Refit with hessian = TRUE to inspect covariance matrices.")
  }
  # Busca a matriz solicitada ("hessian", "opg" ou "sandwich").
  result <- object$inference$matrices[[method]]
  # Se a matriz solicitada foi calculada com sucesso, retorna-a.
  if (!is.null(result)) {
    # Devolve a matriz k x k devidamente nomeada.
    return(result)
  }
  # Caso contrario, emite aviso claro e devolve uma matriz de NAs com mesmas dimensoes.
  warning("Covariance '", method, "' unavailable. Inspect summary(object).", call. = FALSE)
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
    df    = if (is.null(object$edf)) length(coef(object)) else object$edf,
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
  # Outro parametro da distribuicao, na escala natural (ex.: type = "sigma").
  if (is.character(type) && length(type) == 1L &&
      type %in% names(object$state$extra)) {
    out <- rep(NA_real_, length(object$state$mu))
    ix <- object$keep
    out[ix] <- rep_len(extra_at(object$state$extra, ix)[[type]], length(ix))
    return(out)
  }
  # Valida o tipo de valor ajustado solicitado.
  type <- match.arg(type)
  # Caso 1: usuario pediu a mediana condicional.
  if (identical(type, "median")) {
    # Usa a função quantílica geral quando disponível; para DLS, usa a mediana declarada.
    out <- rep(NA_real_, length(object$state$mu))
    # Apenas observações na verossimilhança condicional possuem ajuste.
    ix <- object$keep
    extra <- extra_at(object$state$extra, ix)
    # Seleciona a função com a parametrização efetivamente definida pela família.
    if (is.function(object$family$median)) {
      # Encaminha todos os argumentos auxiliares declarados, inclusive formas livres.
      fun <- object$family$median
      # Evita fornecer argumentos não aceitos por funções medianas simples.
      extras <- if ("..." %in% names(formals(fun))) extra else extra[intersect(names(extra), names(formals(fun)))]
      # Avalia a mediana declarada no contrato.
      out[ix] <- do.call(fun, c(list(mu = object$state$mu[ix]), extras))
    } else if (is.function(object$family$q)) {
      # Calcula um quantil por observação para funções não vetorizadas.
      out[ix] <- vapply(seq_along(ix), function(i) {
        do.call(object$family$q, c(list(.5, mu = object$state$mu[ix[i]]), extra_at(extra, i)))
      }, numeric(1L))
    } else stop("The family does not provide a median or quantile function.")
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
  if (!is.null(x$model_formula)) x$model_formula else stats::formula(x$call)
}

# ------------------------------------------------------------------------------
# Metodo S3 model.matrix(): retorna a matriz de regressao X do treino.
# ------------------------------------------------------------------------------
model.matrix.garmaflex <- function(object, ...) {
  # Verifica se a matriz de desenho foi armazenada durante o ajuste.
  if (is.null(object$training_design$x)) {
    # Interrompe se o objeto foi criado sem guardar o desenho de treino.
    stop("Design matrix unavailable in this object.")
  }
  # Retorna a matriz X completa (n x p).
  object$training_design$x
}
