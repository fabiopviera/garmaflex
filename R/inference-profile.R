# R/inference-profile.R: intervalos de confianca de Wald e por perfil.

# Funcao objetivo (-logLik condicional) e gradiente de um ajuste sem splines,
# reconstruidos a partir do objeto.
conditional_objective <- function(object) {
  x <- object$training_design$x
  extra_names <- as.character(names(object$state$extra))
  idx <- parameter_index(object)
  past <- garma_history(object)
  filtered <- function(par) {
    tryCatch(suppressWarnings(refilter(object, par)), error = function(e) NULL)
  }
  value <- function(par) {
    model <- filtered(par)
    if (is.null(model)) return(Inf)
    keep <- model$keep
    density <- tryCatch(
      suppressWarnings(do.call(
        model$family$d,
        c(list(model$response[keep], mu = model$state$mu[keep]),
          extra_at(model$state$extra, keep), list(log = TRUE))
      )),
      error = function(e) NA_real_
    )
    if (any(!is.finite(density))) Inf else -sum(density)
  }
  gradient <- function(par) {
    model <- filtered(par)
    out <- if (is.null(model)) NULL else tryCatch(
      suppressWarnings(garma_gradient(
        model$state, par, object$response, object$z, x, object$keep[1L],
        object$family, idx, extra_names, object$ar_lags, object$ma_lags,
        past$ma_init, past$ma_scale, past$ar_type,
        extra_design = object$training_design$extra
      )),
      error = function(e) NULL
    )
    if (is.null(out) || any(!is.finite(out))) objective_gradient(value, par) else out
  }
  list(value = value, gradient = gradient)
}

# Limites por perfil do parametro j: valores em que a log-verossimilhanca,
# maximizada nos demais parametros, cai qchisq(level, 1) / 2 abaixo do maximo.
profile_limits <- function(object, j, level) {
  target <- conditional_objective(object)
  estimate <- coef(object)
  others <- seq_along(estimate)[-j]
  minimum <- target$value(estimate)
  cutoff <- stats::qchisq(level, 1) / 2
  lowest <- minimum
  warm <- estimate[others]

  excess <- function(fixed) {
    fill <- function(rest) {
      full <- estimate
      full[j] <- fixed
      full[others] <- rest
      full
    }
    value <- if (!length(others)) {
      target$value(fill(numeric()))
    } else {
      if (!is.finite(target$value(fill(warm)))) warm <<- estimate[others]
      if (!is.finite(target$value(fill(warm)))) return(1e6)
      opt <- stats::nlminb(warm, function(rest) target$value(fill(rest)),
                           function(rest) target$gradient(fill(rest))[others],
                           control = list(eval.max = 1000L, iter.max = 500L))
      warm <<- opt$par
      opt$objective
    }
    if (!is.finite(value)) return(1e6)
    lowest <<- min(lowest, value)
    value - minimum - cutoff
  }

  se <- sqrt(diag(vcov(object)))[j]
  if (!is.finite(se) || se <= 0) se <- 0.1 * max(1, abs(estimate[j]))
  first_step <- unname(stats::qnorm((1 + level) / 2) * se)
  side <- function(sign) {
    warm <<- estimate[others]
    step <- first_step
    inner <- unname(estimate[j])
    f_inner <- -cutoff
    # Afasta-se da estimativa ate cruzar o corte e refina com uniroot().
    for (k in 1:15) {
      outer <- unname(estimate[j]) + sign * step
      f_outer <- excess(outer)
      if (f_outer > 0) {
        ends <- if (sign > 0) c(inner, outer) else c(outer, inner)
        f_ends <- if (sign > 0) c(f_inner, f_outer) else c(f_outer, f_inner)
        return(stats::uniroot(excess, ends, f.lower = f_ends[1L],
                              f.upper = f_ends[2L], tol = 1e-4 * first_step)$root)
      }
      inner <- outer
      f_inner <- f_outer
      step <- 1.5 * step
    }
    NA_real_
  }
  limits <- c(side(-1), side(1))
  list(limits = limits, better = lowest < minimum - 1e-3)
}

# Intervalos na escala dos coeficientes (parametros auxiliares: escala do link).
confint.garmaflex <- function(object, parm, level = 0.95,
                              method = c("wald", "profile"), ...) {
  method <- match.arg(method)
  check_level(level)
  estimate <- coef(object)
  if (missing(parm)) parm <- names(estimate)
  if (is.numeric(parm)) parm <- names(estimate)[parm]
  if (!length(parm) || anyNA(parm) || !all(parm %in% names(estimate))) {
    stop("parm must name coefficients of the model: ",
         paste(names(estimate), collapse = ", "), ".")
  }
  if (method == "wald") return(stats::confint.default(object, parm, level))

  if (!is.null(object$additive)) {
    stop("Profile intervals are not available for models with splines.")
  }
  if (isTRUE(object$updated)) {
    stop("Profile intervals need the original fit, before garma_update().")
  }
  if (!isTRUE(object$convergence == 0L)) {
    stop("Profile intervals need a converged fit.")
  }
  # Mesmo formato do intervalo de Wald.
  out <- stats::confint.default(object, parm, level)
  out[] <- NA_real_
  better <- FALSE
  for (nm in parm) {
    profile <- profile_limits(object, match(nm, names(estimate)), level)
    out[nm, ] <- profile$limits
    better <- better || profile$better
  }
  if (better) {
    warning("Profiling found a higher likelihood than the fitted model, so the ",
            "limits are not valid. Refit with n_starts > 1.", call. = FALSE)
  }
  open <- rownames(out)[rowSums(is.na(out)) > 0L]
  if (length(open)) {
    warning("The profile does not reach the cutoff for ", paste(open, collapse = ", "),
            ": the parameter may be weakly identified.", call. = FALSE)
  }
  out
}
