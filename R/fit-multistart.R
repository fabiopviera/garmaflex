# R/fit-multistart.R: varios pontos iniciais para os coeficientes AR e MA.

# O primeiro ponto e o padrao (ou o informado em start). Os demais mudam apenas
# AR e MA, com sinais opostos primeiro: e onde surgem os otimos locais.
# ma_unit converte o coeficiente MA quando a inovacao esta na escala de y.
starting_points <- function(start, idx, n_starts, ar_type, ma_unit = 1) {
  patterns <- rbind(c(0.6, -0.4), c(-0.6, 0.4), c(0.5, 0.3), c(-0.5, -0.3))
  others <- lapply(seq_len(n_starts - 1L), function(i) {
    new <- start
    new[idx$ar] <- patterns[i, 1L] / max(1L, length(idx$ar))
    new[idx$ma] <- patterns[i, 2L] / max(1L, length(idx$ma)) * ma_unit
    # Na recursao direta, o nivel da serie e b / (1 - soma dos AR).
    level <- 1 - sum(start[idx$ar])
    if (ar_type == "direct" && level > 0.05) {
      new[idx$beta] <- start[idx$beta] * (1 - sum(new[idx$ar])) / level
    }
    new
  })
  c(list(start), others)
}

# Otimiza a partir de cada ponto. A escolha e o menor objetivo entre os ajustes
# convergidos e com raizes admissiveis; empates ficam com o primeiro ponto.
# Com varios pontos, o erro em um deles nao impede os demais.
optimize_from <- function(points, optimize, objective, admissible) {
  first_error <- NULL
  runs <- if (length(points) == 1L) {
    list(optimize(points[[1L]], TRUE))
  } else {
    lapply(seq_along(points), function(i) {
      if (!is.finite(objective(points[[i]]))) return(NULL)
      tryCatch(
        if (i == 1L) optimize(points[[1L]], TRUE) else
          suppressWarnings(optimize(points[[i]], FALSE)),
        error = function(e) {
          if (is.null(first_error)) first_error <<- conditionMessage(e)
          NULL
        }
      )
    })
  }
  value <- vapply(runs, function(r) if (is.null(r)) NA_real_ else r$value, numeric(1))
  code <- vapply(runs, function(r) if (is.null(r)) NA_integer_ else r$code, integer(1))
  stable <- vapply(runs, function(r) !is.null(r) && admissible(r$par), logical(1))
  good <- is.finite(value) & code %in% 0L & stable
  pool <- if (any(good)) good else is.finite(value)
  if (!any(pool)) {
    pool <- !vapply(runs, is.null, logical(1))
    if (!any(pool)) stop("The optimization failed at every starting point: ", first_error)
    chosen <- which(pool)[1L]
  } else {
    chosen <- which(pool & value <= min(value[pool]) + 1e-6)[1L]
  }
  list(best = runs[[chosen]],
       par = lapply(runs, function(r) if (is.null(r)) NULL else r$par),
       table = data.frame(start = seq_along(points), objective = value,
                          convergence = code, stable = stable,
                          selected = seq_along(points) == chosen))
}
