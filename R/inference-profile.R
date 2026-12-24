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
# Situacao de cada limite:
#   cutoff        o corte foi atingido;
#   boundary      o dominio do parametro termina antes do corte;
#   not_reached   o perfil nao chega ao corte na faixa examinada;
#   not_converged um reajuste necessario nao convergiu.
profile_limits <- function(object, j, level) {
  target <- conditional_objective(object)
  estimate <- coef(object)
  others <- seq_along(estimate)[-j]
  minimum <- target$value(estimate)
  cutoff <- stats::qchisq(level, 1) / 2
  lowest <- minimum
  warm <- estimate[others]
  settled <- TRUE
  # Escala de cada coeficiente; sem covariancia valida, 10% do valor.
  errors <- sqrt(diag(vcov(object)))
  unusable <- !is.finite(errors) | errors <= 0
  errors[unusable] <- 0.1 * pmax(1, abs(estimate))[unusable]

  fill <- function(fixed, rest) {
    full <- estimate
    full[j] <- fixed
    full[others] <- rest
    full
  }
  # nlminb() pode devolver codigo 1 em um maximo legitimo. Nesse caso, o escore
  # restante, medido em erros padrao, decide.
  maximize <- function(fixed, from) {
    opt <- stats::nlminb(from, function(rest) target$value(fill(fixed, rest)),
                         function(rest) target$gradient(fill(fixed, rest))[others],
                         control = list(eval.max = 1000L, iter.max = 500L))
    if (opt$convergence != 0L) {
      slope <- target$gradient(fill(fixed, opt$par))[others] * errors[others]
      if (all(is.finite(slope)) && all(abs(slope) < 0.05)) opt$convergence <- 0L
    }
    opt
  }
  # Queda alem do corte com o parametro fixo; NA fora do dominio do modelo.
  excess <- function(fixed) {
    settled <<- TRUE
    if (!length(others)) {
      value <- target$value(fill(fixed, numeric()))
    } else {
      if (!is.finite(target$value(fill(fixed, warm)))) warm <<- estimate[others]
      if (!is.finite(target$value(fill(fixed, warm)))) return(NA_real_)
      opt <- maximize(fixed, warm)
      if (opt$convergence != 0L &&
          is.finite(target$value(fill(fixed, estimate[others])))) {
        again <- maximize(fixed, estimate[others])
        if (again$convergence == 0L || again$objective < opt$objective) opt <- again
      }
      warm <<- opt$par
      value <- opt$objective
      settled <<- opt$convergence == 0L
    }
    if (!is.finite(value)) return(NA_real_)
    lowest <<- min(lowest, value)
    value - minimum - cutoff
  }

  first_step <- unname(stats::qnorm((1 + level) / 2) * errors[j])
  tolerance <- 1e-4 * first_step

  crossing <- function(inner, f_inner, outer, f_outer) {
    ends <- c(inner, outer)
    f_ends <- c(f_inner, f_outer)
    ix <- order(ends)
    root <- tryCatch(
      stats::uniroot(function(v) {
        f <- excess(v)
        if (is.na(f)) stop("outside the domain")
        f
      }, ends[ix], f.lower = f_ends[ix[1L]], f.upper = f_ends[ix[2L]],
      tol = tolerance)$root,
      error = function(e) NA_real_
    )
    if (is.na(root)) return(list(limit = NA_real_, status = "not_converged"))
    excess(root)
    list(limit = root, status = if (settled) "cutoff" else "not_converged")
  }

  side <- function(sign) {
    warm <<- estimate[others]
    center <- unname(estimate[j])
    step <- first_step
    inner <- center
    f_inner <- -cutoff
    outside <- NA_real_
    # Afasta-se da estimativa ate cruzar o corte. Ao sair do dominio, passa a
    # dividir ao meio a distancia entre o ultimo valor valido e o invalido.
    for (k in 1:60) {
      outer <- if (is.na(outside)) center + sign * step else (inner + outside) / 2
      f_outer <- excess(outer)
      if (is.na(f_outer)) {
        outside <- outer
      } else if (f_outer > 0) {
        return(crossing(inner, f_inner, outer, f_outer))
      } else {
        inner <- outer
        f_inner <- f_outer
        step <- 1.5 * step
      }
      if (is.na(outside)) {
        if (k >= 15L) return(list(limit = NA_real_, status = "not_reached"))
      } else if (abs(outside - inner) < tolerance) {
        return(list(limit = inner, status = "boundary"))
      }
    }
    list(limit = NA_real_, status = "not_converged")
  }
  sides <- list(side(-1), side(1))
  list(limits = vapply(sides, function(s) s$limit, numeric(1)),
       status = vapply(sides, function(s) s$status, character(1)),
       better = lowest < minimum - 1e-3)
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
  status <- array("cutoff", dim(out), dimnames(out))
  better <- FALSE
  for (nm in parm) {
    profile <- profile_limits(object, match(nm, names(estimate)), level)
    out[nm, ] <- profile$limits
    status[nm, ] <- profile$status
    better <- better || profile$better
  }
  if (better) {
    warning("Profiling found a higher likelihood than the fitted model, so the ",
            "limits are not valid. Refit with n_starts > 1.", call. = FALSE)
  }
  with_status <- function(value) {
    paste(rownames(out)[rowSums(status == value) > 0L], collapse = ", ")
  }
  if (any(status == "not_reached")) {
    warning("The profile does not reach the cutoff for ", with_status("not_reached"),
            ": the parameter may be weakly identified.", call. = FALSE)
  }
  if (any(status == "boundary")) {
    warning("The parameter space ends before the cutoff for ", with_status("boundary"),
            ": that limit is the boundary, not a likelihood crossing.", call. = FALSE)
  }
  if (any(status == "not_converged")) {
    warning("A refit did not converge in the profile of ",
            with_status("not_converged"), ": that limit is not reliable.",
            call. = FALSE)
  }
  if (any(status != "cutoff")) attr(out, "status") <- status
  out
}
