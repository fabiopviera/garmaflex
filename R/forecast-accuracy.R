# R/forecast-accuracy.R: metricas de previsao fora da amostra.

# CRPS da distribuicao empirica das trajetorias simuladas,
# mean|X - y| - 0.5 * mean|X - X'|, com o segundo termo obtido por ordenacao.
crps_sample <- function(x, observed) {
  x <- sort(x)
  n <- length(x)
  mean(abs(x - observed)) - sum((2 * seq_len(n) - n - 1) * x) / n^2
}

# Escore logaritmico negativo: a densidade preditiva em cada horizonte e a media
# das densidades condicionais das trajetorias.
log_score <- function(log_density) {
  apply(log_density, 1L, function(l) {
    top <- max(l)
    if (is.na(top)) return(NA_real_)
    if (!is.finite(top)) return(-top)
    -(top + log(mean(exp(l - top))))
  })
}

# Escore do intervalo central: largura mais 2 / alpha vezes a distancia do
# valor observado ao limite ultrapassado.
interval_score <- function(lower, upper, observed, level) {
  alpha <- 1 - level
  (upper - lower) + 2 / alpha * (pmax(lower - observed, 0) + pmax(observed - upper, 0))
}

check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L ||
      !is.finite(level) || level <= 0 || level >= 1) {
    stop("level must be a number strictly between 0 and 1.")
  }
}

# Previsoes e escores por horizonte. newdata segue imediatamente o treino e
# a resposta observada entra apenas nas metricas, nunca na previsao.
accuracy_table <- function(object, newdata, level, nsim, seed, uncertainty,
                           innovation, nboot) {
  observed <- observed_response(object, newdata)
  paths <- simulate_paths(object, nsim, seed, newdata, NULL, uncertainty,
                          innovation, nboot, observed)
  draws <- paths$draws
  # Com residuos reamostrados, a distribuicao preditiva nao tem densidade.
  logs <- if (innovation == "residual") {
    rep(NA_real_, length(observed))
  } else {
    log_score(paths$log_density)
  }

  # Mesmo tipo de quantil usado por predict().
  q_type <- if (isTRUE(object$family$discrete) ||
                identical(object$family$type, "Mixed")) 1L else 7L
  limits <- apply(draws, 1L, stats::quantile,
                  probs = c((1 - level) / 2, 0.5, (1 + level) / 2),
                  type = q_type, names = FALSE)
  average <- rowMeans(draws)
  crps <- vapply(seq_along(observed),
                 function(i) crps_sample(draws[i, ], observed[i]), numeric(1))

  # Sem media teorica finita, RMSE e CRPS nao sao definidos.
  finite_mean <- object$family$mean_finite
  if (is.function(finite_mean)) {
    args <- object$state$extra[intersect(names(object$state$extra),
                                         names(formals(finite_mean)))]
    if (!isTRUE(do.call(finite_mean, args))) {
      average[] <- NA_real_
      crps[] <- NA_real_
    }
  }

  data.frame(h        = seq_along(observed),
             observed = observed,
             median   = limits[2L, ],
             mean     = average,
             lower    = limits[1L, ],
             upper    = limits[3L, ],
             crps     = crps,
             logs     = logs,
             interval_score = interval_score(limits[1L, ], limits[3L, ],
                                             observed, level),
             covered  = observed >= limits[1L, ] & observed <= limits[3L, ])
}

# Previsao pontual usada em cada erro. "optimal": mediana no MAE e media no
# RMSE, pois cada escore e minimizado pela respectiva previsao.
accuracy_points <- function(point) {
  c(MAE = if (point == "mean") "mean" else "median",
    RMSE = if (point == "median") "median" else "mean")
}

accuracy_summary <- function(tab, point) {
  used <- accuracy_points(point)
  data.frame(n        = nrow(tab),
             MAE      = mean(abs(tab$observed - tab[[used[["MAE"]]]])),
             RMSE     = sqrt(mean((tab$observed - tab[[used[["RMSE"]]]])^2)),
             CRPS     = mean(tab$crps),
             LogS     = mean(tab$logs),
             IS       = mean(tab$interval_score),
             coverage = mean(tab$covered),
             width    = mean(tab$upper - tab$lower))
}

# Avalia um ajuste em um conjunto de teste.
garma_accuracy <- function(object, newdata, level = 0.95, nsim = 2000L,
                           seed = NULL,
                           point = c("optimal", "median", "mean"),
                           uncertainty = c("none", "parameters", "bootstrap"),
                           innovation = c("model", "residual"),
                           nboot = 200L) {
  uncertainty <- match.arg(uncertainty)
  innovation <- match.arg(innovation)
  point <- match.arg(point)
  if (!inherits(object, "garmaflex")) stop("object must be a garmaflex fit.")
  check_level(level)
  if (!is.data.frame(newdata) || !nrow(newdata)) {
    stop("newdata must be a data.frame with the test observations.")
  }
  tab <- accuracy_table(object, newdata, level, nsim, seed,
                        uncertainty = uncertainty, innovation = innovation,
                        nboot = nboot)
  structure(list(forecasts = tab, overall = accuracy_summary(tab, point),
                 by_horizon = NULL, failures = NULL,
                 level = level, nsim = nsim, point = point,
                 uncertainty = uncertainty, innovation = innovation),
            class = "garma_accuracy")
}

# Validacao com origem movel: ajusta ate a origem, preve h passos e avanca.
# Com refit = FALSE, o ajuste inicial so incorpora as novas observacoes.
garma_cv <- function(formula, data, ..., initial, h = 1L, step = 1L,
                     window = c("expanding", "sliding"), level = 0.95,
                     nsim = 2000L, seed = NULL, hessian = FALSE,
                     trace = FALSE,
                     point = c("optimal", "median", "mean"),
                     refit = TRUE,
                     uncertainty = c("none", "parameters", "bootstrap"),
                     innovation = c("model", "residual"),
                     nboot = 200L) {
  uncertainty <- match.arg(uncertainty)
  innovation <- match.arg(innovation)
  # O sorteio dos parametros precisa da matriz de covariancias.
  if (uncertainty == "parameters" && missing(hessian)) hessian <- TRUE
  window <- match.arg(window)
  point <- match.arg(point)
  check_level(level)
  if (!is.data.frame(data)) stop("data must be a data.frame in time order.")
  whole <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 1 && v == floor(v)
  }
  if (missing(initial) || !whole(initial) || !whole(h) || !whole(step)) {
    stop("initial, h and step must be positive integers.")
  }
  n <- nrow(data)
  if (initial + h > n) stop("initial + h must not exceed nrow(data).")
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit)) {
    stop("refit must be TRUE or FALSE.")
  }
  if (!refit && window == "sliding") {
    stop("window = 'sliding' requires refit = TRUE.")
  }
  if (!refit && uncertainty == "bootstrap") {
    stop("uncertainty = 'bootstrap' requires refit = TRUE.")
  }

  fit_rows <- function(rows) {
    fit <- suppressWarnings(garma_fit(
      formula = formula, data = data[rows, , drop = FALSE], ...,
      hessian = hessian, trace = trace))
    if (fit$convergence != 0L) {
      stop("The optimizer did not converge (code ", fit$convergence, ").")
    }
    fit
  }
  base <- if (refit) NULL else fit_rows(seq_len(initial))

  origins <- seq.int(initial, n - h, by = step)
  tables <- vector("list", length(origins))
  reasons <- rep(NA_character_, length(origins))

  with_local_seed(seed, {
    for (i in seq_along(origins)) {
      origin <- origins[i]
      first <- if (window == "sliding") origin - initial + 1 else 1
      result <- tryCatch({
        fit <- if (refit) {
          fit_rows(first:origin)
        } else if (origin > initial) {
          garma_update(base, data[(initial + 1):origin, , drop = FALSE])
        } else {
          base
        }
        cbind(origin = origin,
              accuracy_table(fit, data[origin + seq_len(h), , drop = FALSE],
                             level, nsim, NULL, uncertainty = uncertainty,
                             innovation = innovation, nboot = nboot))
      }, error = function(e) e)
      if (inherits(result, "error")) {
        reasons[i] <- conditionMessage(result)
      } else {
        tables[[i]] <- result
      }
    }
  })

  ok <- !vapply(tables, is.null, logical(1))
  if (!any(ok)) stop("No origin produced a forecast. First reason: ", reasons[1L])
  if (any(!ok)) {
    warning(sum(!ok), " of ", length(origins),
            " origins failed; see $failures.", call. = FALSE)
  }
  tab <- do.call(rbind, tables[ok])
  rownames(tab) <- NULL
  by_horizon <- do.call(rbind, lapply(split(tab, tab$h), function(part) {
    cbind(h = part$h[1L], accuracy_summary(part, point))
  }))
  rownames(by_horizon) <- NULL

  structure(list(forecasts = tab, overall = accuracy_summary(tab, point),
                 by_horizon = by_horizon,
                 failures = data.frame(origin = origins[!ok], reason = reasons[!ok]),
                 origins = origins[ok], window = window, refit = refit,
                 level = level, nsim = nsim, point = point,
                 uncertainty = uncertainty, innovation = innovation),
            class = "garma_accuracy")
}

print.garma_accuracy <- function(x, digits = 4L, ...) {
  if (is.null(x$by_horizon)) {
    cat("Out-of-sample forecast accuracy |", nrow(x$forecasts), "steps")
  } else {
    cat("Rolling-origin forecast accuracy |", length(x$origins), "origins |",
        x$window, "window", if (isFALSE(x$refit)) "| fixed parameters")
  }
  used <- accuracy_points(x$point)
  cat(" | interval level", x$level, "\n")
  cat("Point forecast: MAE uses the", used[["MAE"]], "| RMSE uses the",
      used[["RMSE"]], "\n")
  cat("Parameter uncertainty:", x$uncertainty, "| innovations:",
      x$innovation, "\n\n")
  print(x$overall, row.names = FALSE, digits = digits)
  if (!is.null(x$by_horizon)) {
    cat("\nBy horizon:\n")
    print(x$by_horizon, row.names = FALSE, digits = digits)
  }
  if (!is.null(x$failures) && nrow(x$failures)) {
    cat("\nFailed origins:", nrow(x$failures), "(see $failures)\n")
  }
  invisible(x)
}
