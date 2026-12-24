# R/predictor-parameters.R: regressores nos demais parametros da distribuicao.
#
# Um parametro auxiliar pode ser constante (um coeficiente na escala do link)
# ou ter preditor linear W gamma, informado em param_formula. No segundo caso,
# seu valor e um vetor com um elemento por instante. So mu tem dinamica AR/MA.

# Valores nos instantes 'ix'. Parametros constantes nao mudam.
extra_at <- function(extra, ix) {
  if (!any(lengths(extra) > 1L)) return(extra)
  lapply(extra, function(value) if (length(value) > 1L) value[ix] else value)
}

# Preditores dos parametros auxiliares, na escala do link.
extra_links <- function(par, idx, extra_design) {
  pars <- as.character(names(idx$extra_of))
  stats::setNames(lapply(pars, function(nm) {
    gamma <- unname(par[idx$extra_of[[nm]]])
    W <- extra_design[[nm]]
    if (is.null(W)) gamma else unname(drop(W %*% gamma))
  }), pars)
}

# Passa os preditores para a escala da distribuicao.
extra_values <- function(links, family) {
  stats::setNames(lapply(names(links), function(nm) {
    family$inv[[nm]](links[[nm]])
  }), names(links))
}

valid_extra_values <- function(extra, family) {
  all(vapply(names(extra), function(nm) {
    valid_parameter(extra[[nm]], family$valid[[nm]])
  }, logical(1)))
}

# Indice dos coeficientes; reconstruido em objetos de versoes anteriores.
parameter_index <- function(object) {
  if (!is.null(object$index)) return(object$index)
  build_parameter_index(object$training_design$x, object$ar_lags, object$ma_lags,
                        as.character(names(object$state$extra)))
}

# Variaveis de um preditor que mudam ao longo da serie. Constantes do ambiente,
# como pi ou o numero de nos de uma base, ficam de fora.
series_variables <- function(variables, data, n) {
  from_data <- variables %in% names(data)
  from_env <- vapply(variables, function(v) {
    value <- get0(v, envir = attr(variables, "env"))
    n > 1L && !is.function(value) && NROW(value) == n
  }, logical(1))
  as.character(variables[from_data | from_env])
}

# As variaveis sao lidas dos termos ja expandidos (y ~ . incluido), sem a resposta.
predictor_variables <- function(terms, data, n) {
  terms <- stats::delete.response(terms)
  series_variables(structure(all.vars(attr(terms, "variables")),
                             env = environment(terms)), data, n)
}

response_variables <- function(formula, data, n) {
  series_variables(structure(all.vars(formula[[2L]]), env = environment(formula)),
                   data, n)
}

# A resposta do proprio instante nao pode explicar os parametros da sua
# distribuicao. Em respostas como y / pop, pop pode ser regressor.
check_response_use <- function(response, predictors, where) {
  if (length(response) && all(response %in% predictors)) {
    stop("The response (", paste(response, collapse = ", "), ") cannot be a regressor in ",
         where, ". Use ar_lags for its past values.")
  }
}

# Sem esta verificacao, o R buscaria no ambiente a covariavel ausente.
check_newdata <- function(newdata, needed) {
  absent <- setdiff(needed, names(newdata))
  if (length(absent)) {
    stop("newdata must contain the covariates of the model. Missing: ",
         paste(absent, collapse = ", "), ".")
  }
}

check_future_rows <- function(design, newdata) {
  if (is.data.frame(newdata) && nrow(design) != nrow(newdata)) {
    stop("The future covariates have ", nrow(design), " rows, but newdata has ",
         nrow(newdata), ".")
  }
}

# Le param_formula e monta as matrizes W. Uma formula so com intercepto equivale
# ao parametro constante e nao gera matriz.
parameter_design <- function(param_formula, data, pars) {
  out <- list(design = list(), terms = list())
  if (is.null(param_formula)) return(out)
  nms <- names(param_formula)
  if (!is.list(param_formula) || (length(param_formula) && is.null(nms)) ||
      any(!nzchar(nms)) || anyDuplicated(nms)) {
    stop("param_formula must be a named list, such as list(sigma = ~ x).")
  }
  if ("mu" %in% nms) stop("Use the main formula for the predictor of mu.")
  unknown <- setdiff(nms, pars)
  if (length(unknown)) {
    stop("Unknown parameter in param_formula: ", paste(unknown, collapse = ", "),
         ". Available: ", if (length(pars)) paste(pars, collapse = ", ") else "none", ".")
  }
  for (nm in nms) {
    formula <- param_formula[[nm]]
    if (!inherits(formula, "formula") || length(formula) != 2L) {
      stop("param_formula$", nm, " must be a one-sided formula, such as ~ x.")
    }
    if (formula_calls(formula, c("s", "te", "ti", "t2", "offset")) ||
        "." %in% all.vars(formula)) {
      stop("param_formula accepts linear terms only, without s(), offset() or '.'.")
    }
    frame <- stats::model.frame(formula, data, na.action = stats::na.fail)
    terms <- stats::terms(frame)
    if (!length(attr(terms, "term.labels"))) {
      if (attr(terms, "intercept") == 1L) next
      stop("param_formula$", nm, " has no terms.")
    }
    W <- stats::model.matrix(terms, frame)
    if (nrow(W) != nrow(data) || any(!is.finite(W))) {
      stop("Invalid covariates in param_formula$", nm, ".")
    }
    out$design[[nm]] <- W
    out$terms[[nm]] <- list(formula = formula, terms = terms,
                            covariates = predictor_variables(terms, data, nrow(data)),
                            xlevels = stats::.getXlevels(terms, frame),
                            contrasts = attr(W, "contrasts"))
  }
  out
}

# Matrizes W para novas observacoes.
future_extra_design <- function(object, newdata) {
  lapply(object$param_terms, function(p) {
    # Ajustes anteriores a 0.8.1 nao guardam os nomes.
    needed <- p$covariates
    if (is.null(needed)) {
      needed <- predictor_variables(p$terms, NULL, length(object$response))
    }
    check_newdata(newdata, needed)
    frame <- stats::model.frame(p$terms, newdata, na.action = stats::na.fail,
                                xlev = p$xlevels)
    W <- stats::model.matrix(p$terms, frame, contrasts.arg = p$contrasts)
    check_future_rows(W, newdata)
    if (any(!is.finite(W))) stop("Invalid future covariates.")
    W
  })
}

# Parametros auxiliares nos instantes passados 'history' e nos futuros.
forecast_extra <- function(object, design, history) {
  extra <- object$state$extra
  modelled <- names(design$extra)
  if (!length(modelled)) return(extra)
  links <- extra_links(coef(object), parameter_index(object), design$extra)
  future <- extra_values(links[modelled], object$family)
  if (!valid_extra_values(future, object$family)) return(NULL)
  for (nm in modelled) extra[[nm]] <- c(extra[[nm]][history], future[[nm]])
  extra
}

# A media condicional e finita em todos os passos futuros?
finite_mean_ahead <- function(object, newdata, h = NULL) {
  finite <- object$family$mean_finite
  if (!is.function(finite)) return(TRUE)
  design <- future_design(object, newdata, h)
  extra <- forecast_extra(object, design, integer())
  if (is.null(extra)) return(FALSE)
  extra <- extra[intersect(names(extra), names(formals(finite)))]
  all(vapply(seq_len(nrow(design$x)), function(i) {
    isTRUE(do.call(finite, extra_at(extra, i)))
  }, logical(1)))
}
