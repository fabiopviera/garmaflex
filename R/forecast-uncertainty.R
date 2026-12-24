# R/forecast-uncertainty.R: incerteza dos parametros, inovacoes reamostradas
# e atualizacao do estado sem reajuste.

# Recalcula a trajetoria filtrada do modelo com outros parametros ou dados.
# Devolve NULL quando o ponto e invalido.
refilter <- function(object, par = coef(object), y = object$response,
                     x = object$training_design$x,
                     offset = object$training_design$offset) {
  family <- object$family
  past <- garma_history(object)
  n <- length(y)
  first <- object$keep[1L]
  keep <- seq.int(first, n)

  # Ordem dos parametros: regressao, AR, MA e auxiliares na escala do link.
  sizes <- c(length(object$beta), length(object$ar), length(object$ma))
  block <- function(k) par[sum(sizes[seq_len(k - 1L)]) + seq_len(sizes[k])]
  beta <- block(1L)
  ar <- block(2L)
  ma <- block(3L)
  extra_names <- names(object$state$extra)
  extra <- stats::setNames(lapply(seq_along(extra_names), function(i) {
    unname(family$inv[[extra_names[i]]](par[sum(sizes) + i]))
  }), extra_names)
  for (nm in extra_names) {
    if (!valid_parameter(extra[[nm]], family$valid[[nm]])) return(NULL)
  }

  b <- if (length(beta)) unname(drop(x %*% beta) + offset) else offset
  z <- transform_response(y, family)
  if (length(z) != n || any(!is.finite(z))) {
    if (length(ar) || length(ma)) return(NULL)
    z <- rep(NA_real_, n)
  }
  path <- walk_garma(
    b = b, z = z, y = y, ar = ar, ma = ma,
    ar_lags = object$ar_lags, ma_lags = object$ma_lags, first = first,
    family = family, extra = extra, ma_init = past$ma_init,
    ma_scale = past$ma_scale, ar_type = past$ar_type, mode = "fit"
  )
  if (is.null(path)) return(NULL)
  mu_raw <- if (!is.null(path$mu)) {
    path$mu
  } else {
    suppressWarnings(family$inv$mu(path$eta))
  }
  if (!valid_parameter(mu_raw[keep], family$valid$mu)) return(NULL)

  eta <- mu <- rep(NA_real_, n)
  eta[keep] <- path$eta[keep]
  mu[keep] <- mu_raw[keep]
  object$coefficients <- par
  object$beta <- beta
  object$ar <- ar
  object$ma <- ma
  object$response <- y
  object$z <- z
  object$keep <- keep
  object$training_design$x <- x
  object$training_design$offset <- offset
  object$state <- list(nll = NA_real_, b = b, eta = eta, mu = mu,
                       eta_raw = path$eta, mu_raw = mu_raw, extra = extra)
  object$roots <- list(ar = lag_roots(ar, object$ar_lags, -1),
                       ma = lag_roots(ma, object$ma_lags, 1))
  object
}

# Aceita um conjunto de parametros se o estado e valido. Raizes admissiveis so
# sao exigidas quando o proprio ajuste as tem.
accept_parameters <- function(object, par) {
  new <- tryCatch(refilter(object, par), error = function(e) NULL)
  if (is.null(new)) return(NULL)
  if (admissible_roots(object$roots) && !admissible_roots(new$roots)) return(NULL)
  new
}

# Cada chamada devolve o modelo com parametros sorteados de N(estimativa, V).
parameter_sampler <- function(object) {
  V <- object$covariance
  if (is.null(V) || any(!is.finite(V))) {
    stop("uncertainty = 'parameters' needs a valid covariance matrix. ",
         "Refit with hessian = TRUE and check summary(object).")
  }
  e <- eigen(V, symmetric = TRUE)
  root <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(V))
  center <- coef(object)
  function(i, attempt) {
    accept_parameters(object, center + drop(root %*% stats::rnorm(length(center))))
  }
}

# Simula uma serie do modelo ajustado e reestima os parametros.
bootstrap_parameters <- function(object) {
  past <- garma_history(object)
  design <- object$training_design
  ix <- object$keep
  path <- walk_garma(
    b = object$state$b, z = object$z, y = object$response,
    ar = object$ar, ma = object$ma,
    ar_lags = object$ar_lags, ma_lags = object$ma_lags, first = ix[1L],
    family = object$family, extra = object$state$extra,
    ma_init = past$ma_init, ma_scale = past$ma_scale, ar_type = past$ar_type,
    mode = "simulation", eta_init = past$eta, mu_init = past$mu
  )
  if (is.null(path)) stop("Invalid simulated series.")
  y <- object$response
  y[ix] <- path$y[ix]

  refit <- function(optimizer, control, method) {
    suppressWarnings(fit_garma_design(
      y = y, x = design$x, offset = design$offset, dist = object$family,
      ar_lags = object$ar_lags, ma_lags = object$ma_lags,
      condition = ix[1L] - 1L, ma_init = past$ma_init,
      ma_scale = past$ma_scale, ar_type = past$ar_type,
      start = coef(object), optimizer = optimizer, control = control,
      hessian = FALSE, trace = "none", method = method,
      penalty = object$design_penalty,
      gradient = object$gradient
    ))
  }
  method <- if (object$optimizer == "optim" && !is.null(object$optim_method)) {
    object$optim_method
  } else {
    "BFGS"
  }
  fit <- tryCatch(refit(object$optimizer, design$control, method),
                  error = function(e) NULL)
  # Segunda tentativa com o outro otimizador.
  if (!isTRUE(fit$convergence == 0L)) {
    other <- if (object$optimizer == "nlminb") "optim" else "nlminb"
    fit <- refit(other, list(), "BFGS")
  }
  if (!isTRUE(fit$convergence == 0L)) stop("The refit did not converge.")
  coef(fit)
}

# As reestimativas se afastam da estimativa (center) por um vies parecido com
# o que a estimativa tem em relacao ao verdadeiro valor. A correcao desconta os
# dois. Se o modelo corrigido for invalido, ela e reduzida aos poucos.
correct_bias <- function(object, draws) {
  shift <- 2 * (colMeans(draws) - coef(object))
  lapply(seq_len(nrow(draws)), function(i) {
    for (size in seq(1, 0, by = -0.1)) {
      new <- accept_parameters(object, draws[i, ] - size * shift)
      if (!is.null(new)) return(new)
    }
    NULL
  })
}

# Reestima em nboot series simuladas e corrige o vies. A previsao parte sempre
# da serie observada, refiltrada com os parametros de cada replica.
bootstrap_sampler <- function(object, nboot) {
  if (isTRUE(object$updated)) {
    stop("uncertainty = 'bootstrap' is not available after garma_update(). ",
         "Use 'parameters' or refit the model.")
  }
  draws <- lapply(seq_len(nboot), function(i) {
    tryCatch(bootstrap_parameters(object), error = function(e) NULL)
  })
  models <- correct_bias(object, valid_draws(draws))
  models <- models[!vapply(models, is.null, logical(1))]
  if (length(models) < 2L) stop("Fewer than two valid bootstrap refits.")
  if (length(models) < nboot) {
    warning(nboot - length(models), " of ", nboot,
            " bootstrap refits were discarded.", call. = FALSE)
  }
  function(i, attempt) models[[(i + attempt - 2L) %% length(models) + 1L]]
}

# Junta as reestimativas validas em uma matriz, uma por linha.
valid_draws <- function(draws) {
  ok <- vapply(draws, function(par) !is.null(par) && all(is.finite(par)),
               logical(1))
  if (sum(ok) < 2L) stop("Fewer than two valid bootstrap refits.")
  do.call(rbind, draws[ok])
}

# Menor inteiro y >= 0 com F(y) >= u, para familias discretas sem quantil.
discrete_quantile <- function(p, u, ...) {
  vapply(u, function(prob) {
    low <- -1
    high <- 1
    while (p(high, ...) < prob && high < 1e15) {
      low <- high
      high <- 2 * high
    }
    while (high - low > 1) {
      middle <- floor((low + high) / 2)
      if (p(middle, ...) >= prob) high <- middle else low <- middle
    }
    high
  }, numeric(1))
}

# Troca o gerador da familia: u vem dos residuos PIT do ajuste, nao da uniforme.
resample_innovations <- function(object) {
  family <- object$family
  if (!is.function(family$q) && !isTRUE(family$discrete)) {
    stop("innovation = 'residual' needs the quantile function (q) of the family.")
  }
  eps <- .Machine$double.eps
  pool <- residuals(object, type = "pit")[object$keep]
  pool <- pmin(pmax(pool, eps), 1 - eps)
  unit <- legacy_unit_generator(family)
  object$family$r <- function(n, ...) {
    u <- pool[sample.int(length(pool), n, replace = TRUE)]
    y <- if (is.function(family$q)) {
      family$q(u, ...)
    } else {
      discrete_quantile(family$p, u, ...)
    }
    if (unit) unit_interior(y) else y
  }
  object
}

# Resposta observada em newdata, na escala da formula.
observed_response <- function(object, newdata) {
  formula <- object$model_formula
  if (!any(all.vars(formula[[2L]]) %in% names(newdata))) {
    stop("newdata must contain the observed response.")
  }
  observed <- eval(formula[[2L]], newdata, environment(formula))
  if (!is.numeric(observed) || length(observed) != nrow(newdata) ||
      any(!is.finite(observed))) {
    stop("The observed response in newdata must be finite and numeric.")
  }
  as.numeric(observed)
}

# Incorpora novas observacoes sem reestimar os parametros.
garma_update <- function(object, newdata) {
  if (!inherits(object, "garmaflex") || is.null(object$training_design)) {
    stop("Supply an object fitted by garma_fit().")
  }
  if (!is.data.frame(newdata) || !nrow(newdata)) {
    stop("newdata must be a data.frame with the new observations.")
  }
  y <- observed_response(object, newdata)
  if (!valid_response(y, object$family)) {
    stop("The new observations are outside the support of the family.")
  }
  future <- future_design(object, newdata, NULL)
  old <- object$training_design
  out <- refilter(object, y = c(object$response, y),
                  x = rbind(old$x, future$x),
                  offset = c(old$offset, future$offset))
  if (is.null(out)) stop("The updated series produces an invalid state.")
  out$updated <- TRUE
  out
}
