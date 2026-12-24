library(garmaflex)
ns <- asNamespace("garmaflex")
quiet <- function(expr) suppressWarnings(expr)

simulate_arma <- function(seed, n = 80, phi = 0.7, theta = -0.5) {
  set.seed(seed)
  data.frame(y = 10 + as.numeric(arima.sim(list(ar = phi, ma = theta), n)))
}

# Mais pontos nunca pioram o maximo, e a tabela registra a escolha.
for (scale in c("predictor", "response")) {
  for (type in c("centered", "direct")) {
    d <- simulate_arma(3)
    d$g <- exp(d$y / 10)
    one <- quiet(garma_fit(g ~ 1, d, family = gamlss.dist::GA, ar_lags = 1,
                           ma_lags = 1, ma_scale = scale, ar_type = type,
                           hessian = FALSE, trace = FALSE))
    five <- quiet(garma_fit(g ~ 1, d, family = gamlss.dist::GA, ar_lags = 1,
                            ma_lags = 1, ma_scale = scale, ar_type = type,
                            n_starts = 5, hessian = FALSE, trace = FALSE))
    s <- five$starts
    stopifnot(is.null(one$starts), nrow(s) == 5L, sum(s$selected) == 1L,
              identical(names(s), c("start", "logLik", "max_score", "convergence",
                                    "stable", "selected")),
              isTRUE(all.equal(s$max_score[s$selected], five$max_score)),
              isTRUE(all.equal(s$logLik[s$selected], as.numeric(logLik(five)))),
              isTRUE(all.equal(s$logLik[1], as.numeric(logLik(one)))))
    if (one$convergence == 0L && ns$admissible_roots(one$roots)) {
      stopifnot(as.numeric(logLik(five)) >= as.numeric(logLik(one)) - 1e-5)
    }
  }
}

# garma_control() equivale ao argumento direto; sem defasagens, nao ha efeito.
d <- simulate_arma(4)
a <- quiet(garma_fit(y ~ 1, d, ar_lags = 1, ma_lags = 1, n_starts = 3,
                     hessian = FALSE, trace = FALSE))
b <- quiet(garma_fit(y ~ 1, d, ar_lags = 1, ma_lags = 1,
                     control = garma_control(n_starts = 3, hessian = FALSE,
                                             trace = FALSE)))
static <- garma_fit(y ~ 1, d, n_starts = 3, hessian = FALSE, trace = FALSE)
stopifnot(identical(coef(a), coef(b)), nrow(a$starts) == 3L, is.null(static$starts))
for (bad in list(0, 6, 1.5, "2")) {
  stopifnot(inherits(try(garma_fit(y ~ 1, d, n_starts = bad, trace = FALSE),
                         silent = TRUE), "try-error"))
}

# A escolha ignora ajuste nao convergido ou instavel, mesmo com valor menor.
fake <- list(list(value = 5, code = 0L, par = 0.1), list(value = 1, code = 1L, par = 0.1),
             list(value = 2, code = 0L, par = 2), list(value = 4, code = 0L, par = 0.1))
pick <- ns$optimize_from(as.list(1:4), function(p, main) fake[[p]], function(p) 0,
                         function(par) abs(par) < 1)
stopifnot(identical(pick$best$value, 4), pick$table$selected[4])

# Um erro no primeiro ponto nao impede os demais; sem nenhum ajuste, ha erro.
broken <- ns$optimize_from(as.list(1:3), function(p, main) {
  if (p == 1) stop("falha simulada") else fake[[4]]
}, function(p) 0, function(par) TRUE)
none <- try(ns$optimize_from(as.list(1:2), function(p, main) stop("falha simulada"),
                             function(p) 0, function(par) TRUE), silent = TRUE)
stopifnot(identical(broken$best$value, 4), is.null(broken$par[[1]]),
          is.na(broken$table$objective[1]), broken$table$selected[2],
          inherits(none, "try-error"), grepl("falha simulada", none))

# Com splines, a tabela separa a verossimilhanca do valor penalizado.
curve <- data.frame(y = d$y, v = seq_along(d$y))
smooth <- quiet(garma_fit(y ~ s(v, k = 4), curve, ar_lags = 1, ma_lags = 1,
                          n_starts = 2, hessian = FALSE, trace = FALSE))
best <- smooth$starts[smooth$starts$selected, ]
stopifnot(isTRUE(all.equal(best$logLik, as.numeric(logLik(smooth)))),
          isTRUE(all.equal(best$penalized_logLik, smooth$penalized_log_likelihood)),
          best$penalized_logLik < best$logLik)

# Escore final com e sem Hessiana.
fit <- quiet(garma_fit(y ~ 1, d, ar_lags = 1, trace = FALSE))
fast <- quiet(garma_fit(y ~ 1, d, ar_lags = 1, hessian = FALSE, trace = FALSE))
rough <- quiet(garma_fit(y ~ 1, d, ar_lags = 1, optimizer = "optim",
                         start = c(9, 0, 1), control = list(maxit = 0L),
                         hessian = FALSE, trace = FALSE))
stopifnot(abs(fit$max_score - fit$inference$max_score) < 1e-3,
          fast$max_score < 0.01, rough$max_score > 0.1,
          fit$gradient_use[["calls"]] > 0L, fit$gradient_use[["fallback"]] == 0L)
sel <- quiet(garma_select(y ~ 1, d, ar_grid = list(integer(), 1L),
                          ma_grid = list(integer()), hessian = FALSE))
stopifnot(all(sel$table$max_score < 0.01))

# Cancelamento: no caso (1,1) a correlacao tem formula fechada.
overlap <- function(ar, ma, ar_lags = 1L, ma_lags = 1L) {
  ns$arma_overlap(ar, ma, ar_lags, ma_lags)
}
closed <- function(phi, theta) {
  sqrt((1 - phi^2) * (1 - theta^2)) / (1 + phi * theta)
}
for (pair in list(c(0.8, -0.6), c(0.5, 0.3), c(0.5, -0.45), c(0.3, 0))) {
  stopifnot(isTRUE(all.equal(overlap(pair[1], pair[2]), closed(pair[1], pair[2]))))
}
# (1 - 0.4B)(1 - 0.5B) tem o fator 1 - 0.5B em comum com a parte MA.
stopifnot(overlap(c(0.9, -0.2), -0.5, 1:2, 1L) > 1 - 1e-8,
          isTRUE(all.equal(overlap(0.5, -0.45, 12L, 12L), closed(0.5, -0.45))),
          overlap(numeric(), 0.3, integer(), 1L) == 0)
# Defasagens esparsas: ha raizes proximas, mas nenhum cancelamento.
stopifnot(overlap(c(-0.18959, 0.222), c(0.47857, 0.29543), c(10L, 18L), c(1L, 13L)) < 0.1)
warnings_of <- function(theta) {
  found <- character()
  withCallingHandlers(
    garma_fit(y ~ 1, d, ar_lags = 1, ma_lags = 1, start = c(10, 0.5, theta, 0),
              optimizer = "optim", control = list(maxit = 0L), hessian = FALSE,
              trace = FALSE),
    warning = function(w) {
      found <<- c(found, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  found
}
stopifnot(any(grepl("nearly cancel", warnings_of(-0.45))),
          !any(grepl("nearly cancel", warnings_of(0.3))))

# Depois da atualizacao, summary() e print() separam as amostras.
part <- quiet(garma_fit(y ~ 1, d[1:70, , drop = FALSE], ar_lags = 1, trace = FALSE))
up <- garma_update(part, d[71:80, , drop = FALSE])
for (text in list(capture.output(print(summary(up))), capture.output(print(up)))) {
  stopifnot(any(grepl("10 added after estimation", text)),
            any(grepl("first 70 observations", text)))
}
stopifnot(!any(grepl("Updated state", capture.output(print(summary(part))))))
