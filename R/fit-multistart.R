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
optimize_from <- function(points, optimize, objective, admissible) {
  runs <- lapply(seq_along(points), function(i) {
    # O primeiro ponto segue o caminho normal, com seus erros e avisos.
    if (i == 1L) return(optimize(points[[1L]], TRUE))
    if (!is.finite(objective(points[[i]]))) return(NULL)
    tryCatch(suppressWarnings(optimize(points[[i]], FALSE)),
             error = function(e) NULL)
  })
  value <- vapply(runs, function(r) if (is.null(r)) NA_real_ else r$value, numeric(1))
  code <- vapply(runs, function(r) if (is.null(r)) NA_integer_ else r$code, integer(1))
  stable <- vapply(runs, function(r) !is.null(r) && admissible(r$par), logical(1))
  good <- is.finite(value) & code %in% 0L & stable
  pool <- if (any(good)) good else is.finite(value)
  chosen <- if (any(pool)) which(pool & value <= min(value[pool]) + 1e-6)[1L] else 1L
  list(best = runs[[chosen]],
       table = data.frame(start = seq_along(points), logLik = -value,
                          convergence = code, stable = stable,
                          selected = seq_along(points) == chosen))
}
