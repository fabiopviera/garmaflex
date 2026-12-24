# R/fit-interface.R: interface principal garma_fit().

# ------------------------------------------------------------------------------
# Funcao exportada: interface principal do pacote para ajuste de modelos GARMA.
# ------------------------------------------------------------------------------
garma_fit <- function(formula,
                      data,
                      family = gamlss.dist::NO,
                      ar_lags = integer(),
                      ma_lags = integer(),
                      condition = NULL,
                      zero = 0.1,
                      lag_transform = NULL,
                      distribution = list(),
                      ma_init = c("regression", "zero_error", "baseline", "backcast", "garmafit"),
                      ma_scale = c("predictor", "response"),
                      start = NULL,
                      optimizer = c("nlminb", "optim"),
                      control = list(),
                      hessian = TRUE,
                      trace = TRUE,
                      vcov_method = c("auto", "hessian", "opg", "sandwich"),
                      score_tol = 0.01,
                      trace_every = 25L,
                      method = c("BFGS", "Nelder-Mead", "CG"),
                      sp = 1,
                      knots = NULL,
                      ar_type = c("centered", "direct"),
                      n_starts = 1L,
                      param_formula = NULL) {
  # Registra a chamada original feita pelo usuario (exibida no print/summary).
  call <- match.call()
  gradient <- "semianalytic"
  # Opcoes de garma_control(); argumentos informados diretamente prevalecem.
  if (inherits(control, "garma_control")) {
    if (missing(optimizer)) optimizer <- control$optimizer
    if (missing(method)) method <- control$method
    if (missing(hessian)) hessian <- control$hessian
    if (missing(vcov_method)) vcov_method <- control$vcov_method
    if (missing(score_tol)) score_tol <- control$score_tol
    if (missing(trace)) trace <- control$trace
    if (missing(trace_every)) trace_every <- control$trace_every
    if (!is.null(control$gradient)) gradient <- control$gradient
    if (missing(n_starts) && !is.null(control$n_starts)) n_starts <- control$n_starts
    control <- control$optimizer_control
  }
  # Valida as opcoes de otimizador, metodo de covariancia, inicializacao e escala MA.
  # O argumento method so se aplica a optimizer = "optim".
  algorithm <- resolve_optimizer(optimizer, method)
  optimizer <- algorithm$optimizer
  method <- algorithm$method
  # Valida o metodo de calculo da matriz de covariancia.
  vcov_method <- match.arg(vcov_method)
  # Restaura o padrao por regressao da 0.2.2 e aceita os nomes anteriores.
  ma_init <- match.arg(ma_init)
  # Valida a escala do termo de erro MA ("predictor" ou "response").
  ma_scale <- match.arg(ma_scale)
  # Valida a especificacao AR sem alterar o padrao historico do pacote.
  ar_type <- match.arg(ar_type)
  # Padroniza o modo de exibicao do progresso ("compact", "full" ou "none").
  trace_mode <- normalize_trace_mode(trace)

  # Valida que trace_every e um inteiro positivo unico.
  if (!is.numeric(trace_every) || length(trace_every) != 1L ||
      !is.finite(trace_every) || trace_every < 1 || trace_every != floor(trace_every)) {
    # Interrompe se a frequencia de impressao for invalida.
    stop("trace_every must be a positive integer.")
  }
  # Valida que score_tol e um numero positivo e finito.
  if (!is.numeric(score_tol) || length(score_tol) != 1L ||
      !is.finite(score_tol) || score_tol <= 0) {
    # Interrompe se a tolerancia do escore normalizado for invalida.
    stop("score_tol must be positive and finite.")
  }
  # Valida a constante c ('zero') de Benjamin et al. (2003) em (0, 1).
  if (!is.numeric(zero) || length(zero) != 1L ||
      !is.finite(zero) || zero <= 0 || zero >= 1) {
    # Interrompe caso 'zero' esteja fora do intervalo aberto (0, 1).
    stop("zero must lie strictly between 0 and 1.")
  }

  # Resolve a familia (do gamlss.dist ou criada por garma_family()).
  dist <- resolve_family(family, distribution = distribution,
                         lag_transform = lag_transform, zero = zero)
  # Identifica termos suaves sem avaliar s() como se fosse uma variável comum.
  if (!inherits(formula, "formula") || length(formula) != 3L) stop("Use a two-sided model formula.")
  # Produtos tensoriais ficam reservados para uma etapa posterior.
  if (formula_calls(formula, c("te", "ti", "t2"))) stop("Tensor-product smooths are not supported yet.")
  # A base suave é construída uma única vez e reutilizada na previsão/envelope.
  has_smooth <- formula_calls(formula, "s")
  # A resposta é avaliada separadamente quando há chamadas s().
  additive <- if (has_smooth) garma_spline_design(formula, data, knots, sp) else NULL
  # No caminho paramétrico, preserva integralmente o model.frame já existente.
  frame <- if (has_smooth) stats::model.frame(stats::as.formula(base::call("~", formula[[2L]], 1), env = environment(formula)), data, na.action = stats::na.fail) else stats::model.frame(formula, data, na.action = stats::na.fail)
  # Extrai os termos da formula para futura construcao de newdata em predict().
  terms_obj <- stats::terms(frame)
  # Extrai o vetor da variavel resposta y.
  y <- stats::model.response(frame)
  # Valida se todos os valores de y pertencem ao suporte da familia escolhida.
  if (!valid_response(y, dist)) {
    # Interrompe se houver observacoes fora do suporte (ex.: <= 0 ou >= 1 na Beta).
    stop("Response y is incompatible with the support of family ", dist$id, ".")
  }
  # Constroi a matriz de regressao X a partir da formula e dos dados.
  x <- if (has_smooth) additive$X else stats::model.matrix(terms_obj, frame)
  # Extrai o termo offset da formula, caso o usuario tenha especificado um.
  offset <- if (has_smooth) additive$offset else stats::model.offset(frame)
  # Se nao houver offset na formula, cria um vetor de zeros do tamanho de y.
  if (is.null(offset)) {
    # Offset nulo garante b[t] = x_t' beta.
    offset <- numeric(length(y))
  }

  # Regressores dos demais parametros da distribuicao.
  parameters <- parameter_design(param_formula, data, setdiff(dist$pars, "mu"))

  # Nomes das series usadas na resposta e nos preditores.
  response_names <- response_variables(formula, data, length(y))
  covariates <- predictor_variables(if (has_smooth) additive$terms else terms_obj,
                                    data, length(y))
  if (has_smooth) {
    covariates <- union(covariates, unlist(lapply(additive$smooths,
                                                  function(s) s$object$term)))
  }
  check_response_use(response_names, covariates, "formula")
  for (nm in names(parameters$terms)) {
    check_response_use(response_names, parameters$terms[[nm]]$covariates,
                       paste0("param_formula$", nm))
  }

  # Delega o ajuste numerico completo para o motor interno fit_garma_design().
  fit <- fit_garma_design(
    y           = y,
    x           = x,
    offset      = offset,
    dist        = dist,
    ar_lags     = ar_lags,
    ma_lags     = ma_lags,
    condition   = condition,
    ma_init     = ma_init,
    ma_scale    = ma_scale,
    ar_type     = ar_type,
    start       = start,
    optimizer   = optimizer,
    control     = control,
    hessian     = hessian,
    trace       = trace_mode,
    vcov_method = vcov_method,
    score_tol   = score_tol,
    trace_every = as.integer(trace_every),
    method      = method,
    gradient    = gradient,
    n_starts    = n_starts,
    extra_design = parameters$design,
    penalty     = if (has_smooth) additive$P else NULL
  )

  # Anexa metadados da formula necessarios para print(), summary() e predict().
  fit$call <- call
  # Salva os termos sem a resposta para processar 'newdata' com seguranca.
  fit$terms <- if (has_smooth) additive$terms else stats::delete.response(terms_obj)
  # Salva os niveis dos fatores categoricos presentes no ajuste.
  fit$xlevels <- if (has_smooth) additive$xlevels else stats::.getXlevels(terms_obj, frame)
  # Salva os contrastes utilizados na matriz de regressao.
  fit$contrasts <- if (has_smooth) additive$contrasts else attr(x, "contrasts")
  # Salva a constante 'zero' usada na transformacao das defasagens.
  fit$zero <- zero
  # Salva matriz de desenho, offset e control para reajustes (como no envelope).
  fit$training_design <- list(x = x, offset = offset, control = control,
                              extra = parameters$design)
  fit$param_terms <- parameters$terms
  fit$covariates <- covariates
  fit$response_variables <- response_names
  # Preserva o desenho completo, penalidades, fórmula e bases para auditoria.
  fit$additive <- additive
  # Retém os dados de treinamento para extração dos efeitos.
  if (has_smooth) fit$additive$data <- as.data.frame(data)
  # Armazena a fórmula já avaliada, inclusive se ela veio de uma variável.
  fit$model_formula <- formula
  # Quando os blocos AR e MA fazem quase o mesmo efeito, eles se cancelam.
  fit$overlap <- if (admissible_roots(fit$roots)) {
    arma_overlap(fit$ar, fit$ma, fit$ar_lags, fit$ma_lags)
  } else {
    0
  }
  if (ma_scale == "predictor" && fit$overlap > 0.99) {
    warning("AR and MA terms nearly cancel (correlation between their effects = ",
            format(fit$overlap, digits = 3), "). Their coefficients are weakly ",
            "identified; compare with a model without one AR and one MA term.",
            call. = FALSE)
  }
  # Retorna o objeto ajustado da classe "garmaflex".
  fit
}
