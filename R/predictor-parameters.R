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
                            xlevels = stats::.getXlevels(terms, frame),
                            contrasts = attr(W, "contrasts"))
  }
  out
}

# Matrizes W para novas observacoes.
future_extra_design <- function(object, newdata) {
  lapply(object$param_terms, function(p) {
    frame <- stats::model.frame(p$terms, newdata, na.action = stats::na.fail,
                                xlev = p$xlevels)
    W <- stats::model.matrix(p$terms, frame, contrasts.arg = p$contrasts)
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
