library(garmaflex)
fails_with <- function(expr, text) {
  message <- tryCatch({
    expr
    ""
  }, error = function(e) conditionMessage(e))
  grepl(text, message, fixed = TRUE)
}

set.seed(81)
n <- 100L
x <- rnorm(n)
w <- rnorm(n)
d <- data.frame(y = rnorm(n, 1 + 0.5 * x, exp(-0.5 + 0.3 * w)), x = x, w = w,
                t = seq_len(n), pop = rep(c(2, 3), length.out = n))
fit <- garma_fit(y ~ x, d, ar_lags = 1, param_formula = list(sigma = ~ w),
                 trace = FALSE)

# x e w tambem existem neste ambiente, mas newdata precisa traze-las.
for (size in c(n, 3L)) {
  x <- rnorm(size)
  w <- rnorm(size)
  stopifnot(
    fails_with(predict(fit, data.frame(x = 1:3), nsim = 10), "Missing: w"),
    fails_with(predict(fit, data.frame(w = 1:3), nsim = 10), "Missing: x"),
    fails_with(predict(fit, data.frame(w = 1:3), method = "plugin"), "Missing: x"),
    fails_with(garma_accuracy(fit, d[1:3, c("y", "x")], nsim = 10), "Missing: w"),
    fails_with(garma_update(fit, d[1:3, c("y", "w")]), "Missing: x"),
    nrow(predict(fit, data.frame(x = 1:3), method = "plugin")) == 3L,
    nrow(predict(fit, data.frame(x = 1:3, w = 0), nsim = 10)) == 3L
  )
}

# Covariavel fora de data, tambem em um ajuste salvo sem os nomes.
outside <- rnorm(n)
loose <- garma_fit(y ~ outside, d, trace = FALSE)
old <- loose
old$covariates <- NULL
for (m in list(loose, old)) {
  stopifnot(fails_with(predict(m, data.frame(t = 1:3), nsim = 10), "Missing: outside"),
            nrow(predict(m, data.frame(outside = 1:3), nsim = 10)) == 3L)
}

# Constantes do ambiente nao sao covariaveis; y ~ . e s() sao conferidos.
period <- 12
harmonic <- garma_fit(y ~ cos(2 * pi * t / period), d, trace = FALSE)
dot <- garma_fit(y ~ ., d[c("y", "x", "w")], trace = FALSE)
smooth <- garma_fit(y ~ w + s(x, k = 4), d, trace = FALSE)
stopifnot(nrow(predict(harmonic, data.frame(t = 101:103), nsim = 10)) == 3L,
          fails_with(predict(dot, data.frame(x = 1:3), nsim = 10), "Missing: w"),
          fails_with(predict(smooth, data.frame(w = 1:3), nsim = 10), "Missing: x"))

# A resposta do proprio instante nao pode ser regressor.
for (f in list(y ~ I(abs(y)), y ~ x + I(y^2), log(y + 10) ~ y, y ~ x + s(y, k = 4))) {
  stopifnot(fails_with(garma_fit(f, d, trace = FALSE), "cannot be a regressor"))
}
stopifnot(fails_with(garma_fit(y ~ x, d, trace = FALSE,
                               param_formula = list(sigma = ~ I(abs(y)))),
                     "cannot be a regressor in param_formula$sigma"))

# Denominador da resposta como regressor continua permitido.
rate <- garma_fit(y / pop ~ I(1 / pop), d, trace = FALSE)
stopifnot(rate$convergence == 0L,
          fails_with(garma_accuracy(rate, d[1:2, c("y", "x")], nsim = 10),
                     "newdata must contain"))
