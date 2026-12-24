# R/fit-gradient.R: gradiente da log-verossimilhanca condicional.
#
# A derivada da recursao em relacao a regressao, AR e MA e exata. A derivada da
# log-densidade e numerica, a partir de d, ou vem de 'score' se informado.

# Diferenca central, elemento a elemento.
central_derivative <- function(f, x) {
  h <- .Machine$double.eps^(1 / 3) * pmax(1, abs(x))
  up <- x + h
  down <- x - h
  (f(up) - f(down)) / (up - down)
}

# Derivadas da log-densidade de cada observacao em relacao a eta e a cada
# parametro auxiliar, todas na escala do link. 'extra_par' esta nessa escala,
# com um valor constante ou um por observacao.
density_scores <- function(y, eta, extra_par, dist, score = NULL) {
  natural <- function(par) {
    stats::setNames(lapply(names(par), function(nm) dist$inv[[nm]](par[[nm]])),
                    names(par))
  }
  mu <- dist$inv$mu(eta)
  extra <- natural(extra_par)
  log_density <- function(mu, extra) {
    do.call(dist$d, c(list(y, mu = mu), extra, list(log = TRUE)))
  }
  supplied <- function(nm, link_value) {
    fun <- score[[nm]]
    args <- c(list(y = y, mu = mu), extra)
    if (!"..." %in% names(formals(fun))) {
      args <- args[names(args) %in% names(formals(fun))]
    }
    do.call(fun, args) * central_derivative(dist$inv[[nm]], link_value)
  }

  out <- list(mu = if (is.null(score[["mu"]])) {
    central_derivative(function(e) log_density(dist$inv$mu(e), extra), eta)
  } else {
    supplied("mu", eta)
  })
  for (nm in names(extra_par)) {
    out[[nm]] <- if (is.null(score[[nm]])) {
      central_derivative(function(v) {
        changed <- extra
        changed[[nm]] <- dist$inv[[nm]](v)
        log_density(mu, changed)
      }, extra_par[[nm]])
    } else {
      supplied(nm, extra_par[[nm]])
    }
  }
  if (any(lengths(out) != length(y))) stop("Invalid length in the density scores.")
  out
}

# Derivada da log-densidade de cada observacao (linhas) em relacao a cada
# parametro (colunas: regressao, AR, MA e auxiliares). 'state' e o estado
# filtrado nos parametros 'par'.
score_matrix <- function(state, par, y, z, x, first, dist, idx, extra_names,
                           ar_lags, ma_lags, ma_init, ma_scale, ar_type,
                           score = NULL, extra_design = list()) {
  keep <- seq.int(first, length(y))
  before <- seq_len(first - 1L)
  n_par <- length(idx$beta) + length(idx$ar) + length(idx$ma)
  ar <- par[idx$ar]
  ma <- par[idx$ma]
  extra_par <- extra_at(extra_links(par, idx, extra_design), keep)
  s <- density_scores(y[keep], state$eta_raw[keep], extra_par, dist, score)

  # Parte de d eta_t / d par que nao depende das derivadas defasadas.
  direct <- matrix(0, length(keep), n_par)
  if (length(idx$beta)) direct[, idx$beta] <- x[keep, , drop = FALSE]
  ar_input <- if (ar_type == "centered") z - state$b else z
  for (k in seq_along(ar_lags)) {
    past <- keep - ar_lags[k]
    if (ar_type == "centered" && length(idx$beta)) {
      direct[, idx$beta] <- direct[, idx$beta, drop = FALSE] -
        ar[k] * x[past, , drop = FALSE]
    }
    direct[, idx$ar[k]] <- ar_input[past]
  }

  if (length(ma_lags)) {
    error <- if (ma_scale == "predictor") z - state$eta_raw else y - state$mu_raw
    for (k in seq_along(ma_lags)) direct[, idx$ma[k]] <- error[keep - ma_lags[k]]

    # No trecho inicial, eta so depende dos parametros quando vale b.
    from_b <- !ma_init %in% c("zero_error", "garmafit")
    d_eta <- matrix(0, length(y), n_par)
    if (from_b && length(idx$beta)) {
      d_eta[before, idx$beta] <- x[before, , drop = FALSE]
    }

    if (ma_scale == "predictor") {
      q <- max(ma_lags)
      weights <- numeric(q)
      weights[ma_lags] <- ma
      filtered <- stats::filter(direct, filter = -weights, method = "recursive",
                                init = d_eta[first - seq_len(q), , drop = FALSE])
      d_eta[keep, ] <- as.numeric(filtered)
    } else {
      # Em escala de resposta, o erro passado depende de mu = g^{-1}(eta).
      slope <- central_derivative(dist$inv$mu, state$eta_raw)
      if (!from_b) slope[before] <- 0
      for (t in keep) {
        row <- direct[t - first + 1L, ]
        for (k in seq_along(ma_lags)) {
          past <- t - ma_lags[k]
          row <- row - ma[k] * slope[past] * d_eta[past, ]
        }
        d_eta[t, ] <- row
      }
    }
    direct <- d_eta[keep, , drop = FALSE]
  }

  extra <- lapply(extra_names, function(nm) {
    W <- extra_design[[nm]]
    if (is.null(W)) s[[nm]] else W[keep, , drop = FALSE] * s[[nm]]
  })
  unname(do.call(cbind, c(list(direct * s$mu), extra)))
}

# Gradiente de -logLik, com os argumentos de score_matrix().
garma_gradient <- function(...) -colSums(score_matrix(...))

# Maior escore em modulo, dividido pela raiz da soma dos quadrados das
# contribuicoes. Perto de zero em um otimo; NA se nao puder ser calculado.
max_normalized_score <- function(contributions, penalty_gradient) {
  total <- colSums(contributions) - penalty_gradient
  value <- abs(total) / sqrt(colSums(contributions^2))
  if (all(is.finite(value))) max(value) else NA_real_
}

# Gradiente por diferencas da propria funcao objetivo. So e usado nos pontos em
# que garma_gradient() nao pode ser calculado.
objective_gradient <- function(objective, par) {
  center <- objective(par)
  vapply(seq_along(par), function(j) {
    h <- .Machine$double.eps^(1 / 3) * max(1, abs(par[j]))
    up <- down <- par
    up[j] <- par[j] + h
    down[j] <- par[j] - h
    f_up <- objective(up)
    f_down <- objective(down)
    slope <- if (is.finite(f_up) && is.finite(f_down)) {
      (f_up - f_down) / (2 * h)
    } else if (is.finite(f_up)) {
      (f_up - center) / h
    } else {
      (center - f_down) / h
    }
    if (is.finite(slope)) slope else 0
  }, numeric(1))
}

# Mantem apenas as funcoes de 'score' que concordam com a derivada numerica.
check_score <- function(score, y, eta, extra_par, dist) {
  if (is.null(score)) return(NULL)
  numeric <- density_scores(y, eta, extra_par, dist)
  agrees <- vapply(names(score), function(nm) {
    value <- tryCatch(density_scores(y, eta, extra_par, dist, score[nm])[[nm]],
                      error = function(e) NA_real_)
    isTRUE(all(abs(value - numeric[[nm]]) <= 1e-4 * pmax(1, abs(numeric[[nm]]))))
  }, logical(1))
  if (any(!agrees)) {
    warning("score for ", paste(names(score)[!agrees], collapse = ", "),
            " disagrees with the numerical derivative of the density and was ",
            "ignored.", call. = FALSE)
  }
  score[agrees]
}

# Confere o formato de 'score': lista nomeada de funcoes, uma por parametro.
validate_score <- function(score, pars) {
  if (is.null(score)) return(invisible(NULL))
  ok <- is.list(score) && length(score) && !is.null(names(score)) &&
    !anyDuplicated(names(score)) && all(names(score) %in% pars) &&
    all(vapply(score, is.function, logical(1)))
  if (!ok) {
    stop("score must be a named list of functions, one per parameter (",
         paste(pars, collapse = ", "), ").")
  }
  invisible(NULL)
}
