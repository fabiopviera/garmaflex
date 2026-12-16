library(garmaflex)
set.seed(2026)

# 1) Testa KUM_Q (KARMA) com garma_fit, garma_diagnostics e garma_centiles.
fam_kum <- KUM_Q(tau = 0.5)
n <- 180
y_kum <- fam_kum$garma_distribution$r(n, mu = 0.65, phi = 5)
dat_kum <- data.frame(y = y_kum)
fit_kum <- garma_fit(y ~ 1, dat_kum, family = fam_kum, ar_lags = 1, ma_lags = 1, trace = FALSE)
stopifnot(
  fit_kum$convergence == 0L,
  all(is.finite(coef(fit_kum))),
  all(is.finite(residuals(fit_kum, type = "quantile")[fit_kum$keep])),
  all(is.finite(residuals(fit_kum, type = "cox-snell")[fit_kum$keep])),
  isTRUE(all.equal(fitted(fit_kum, type = "median")[fit_kum$keep], fitted(fit_kum)[fit_kum$keep]))
)

diag_kum <- garma_diagnostics(fit_kum, plot = FALSE)
cent_kum <- garma_centiles(fit_kum, cent = c(10, 50, 90), plot = FALSE)
stopifnot(
  inherits(diag_kum, "garma_diagnostics"),
  nrow(diag_kum$ljung_box) >= 1L,
  inherits(cent_kum, "garma_centiles"),
  identical(colnames(cent_kum$centiles), c("C10", "C50", "C90"))
)

# 2) Testa garma_family() com distribuicao propria (Normal) e garma_select().
my_no <- garma_family(
  name        = "MyNO",
  type        = "Continuous",
  d = function(x, mu, sigma, log = FALSE) stats::dnorm(x, mu, sigma, log = log),
  p = function(q, mu, sigma) stats::pnorm(q, mu, sigma),
  q = function(p, mu, sigma) stats::qnorm(p, mu, sigma),
  r = function(n, mu, sigma) stats::rnorm(n, mu, sigma),
  mu_link     = "identity",
  extra_links = list(sigma = "log"),
  defaults    = list(mu = 0, sigma = 1)
)
dat_no <- data.frame(y = stats::arima.sim(list(ar = 0.5), n = 150))
sel <- garma_select(
  y ~ 1, dat_no, family = my_no,
  ar_grid = list(integer(), 1L),
  ma_grid = list(integer(), 1L),
  criterion = "AIC"
)
stopifnot(
  inherits(sel, "garma_select"),
  sel$condition == 1L,
  all(sel$table$nobs == 149L, na.rm = TRUE),
  inherits(sel$best, "garmaflex"),
  sel$best$convergence == 0L
)

# A mesma Normal, agora sem 'defaults' nem valores iniciais na assinatura.
# O desvio padrao de maxima verossimilhanca usa divisor n.
my_no$garma_defaults <- list()
plain <- garma_fit(y ~ 1, dat_no, family = my_no, trace = FALSE)
stopifnot(plain$convergence == 0L,
          abs(plain$beta - mean(dat_no$y)) < 1e-5,
          abs(plain$state$extra$sigma - sqrt(mean((dat_no$y - mean(dat_no$y))^2))) < 1e-5)
grid <- garma_select(y ~ 1, dat_no, family = my_no,
                     ar_grid = list(integer(), 1L), ma_grid = list(integer(), 1L))
stopifnot(all(grid$table$error == ""), all(is.finite(grid$table$AIC)),
          inherits(grid$best, "garmaflex"), grid$table$eligible[1])

# O AR(1) explosivo vence pelos criterios brutos. O modelo estatico e
# o unico elegivel, mesmo quando o primeiro candidato da grade e o AR.
set.seed(123)
d <- data.frame(y = as.numeric(stats::filter(rnorm(45), 1.06, method = "recursive")))
for (crit in c("AIC", "BIC", "AICc")) {
  sel <- garma_select(y ~ 0, d, ar_grid = list(1L, integer()),
                      ma_grid = list(integer()), criterion = crit)
  t <- sel$table
  stopifnot(all(t$convergence == 0L), t[[crit]][2] < t[[crit]][1],
            identical(t$stable, c(TRUE, FALSE)), identical(t$eligible, t$stable),
            inherits(sel$best, "garmaflex"), length(sel$best$ar) == 0L)
}

# Se toda a grade for inadmissivel, preserva a tabela e evita um falso vencedor.
none <- suppressWarnings(garma_select(y ~ 0, d, ar_grid = list(1L),
                                      ma_grid = list(integer())))
stopifnot(is.null(none$best), !none$table$eligible, !none$table$stable)
# A admissibilidade inclui tambem a invertibilidade MA e exclui a borda.
stopifnot(!garmaflex:::admissible_roots(list(ar = 1.2, ma = 0.99)),
          !garmaflex:::admissible_roots(list(ar = -1, ma = 2)),
          garmaflex:::admissible_roots(list(ar = complex(), ma = 1.01)))

# hessian controla apenas o reajuste. Repassa-lo duas vezes em ... faria
# a grade inteira falhar antes da inicializacao da familia personalizada.
fast <- garma_select(y ~ 1, dat_no, family = my_no, ar_grid = list(1L),
                     ma_grid = list(integer()), hessian = FALSE)
stopifnot(inherits(fast$best, "garmaflex"), is.null(fast$best$inference$hessian))
