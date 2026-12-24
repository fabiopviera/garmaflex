library(garmaflex)

# Reconstruct the full filter input with a zero prefix, including sparse lags.
n <- 36L
first <- 6L
keep <- seq.int(first, n)
b <- 0.6 + sin(seq_len(n) / 5) / 10
y <- rep(c(1, 3, 2, 4), length.out = n)
z <- log(y)
ar_lags <- c(1L, 3L)
ma_lags <- c(1L, 4L)
phi <- c(0.30, -0.08)
theta <- c(0.25, 0.10)
rhs <- numeric(n)
rhs[keep] <- b[keep] +
  phi[1L] * (z[keep - 1L] - b[keep - 1L]) +
  phi[2L] * (z[keep - 3L] - b[keep - 3L]) +
  theta[1L] * z[keep - 1L] + theta[2L] * z[keep - 4L]
reference <- as.numeric(stats::filter(rhs, c(-theta[1L], 0, 0, -theta[2L]),
                                     method = "recursive", init = numeric(4L)))
family <- garmaflex:::resolve_family("PO")
path <- garmaflex:::walk_garma(
  b = b, z = z, y = y, ar = phi, ma = theta, ar_lags = ar_lags,
  ma_lags = ma_lags, first = first, family = family, ma_init = "garmafit"
)
stopifnot(isTRUE(all.equal(path$eta, reference, tolerance = 1e-13)))

# In response scale, a zero predictor with a log link means mu = 1.
response_path <- garmaflex:::walk_garma(
  b = b, z = z, y = y, ar = phi, ma = theta, ar_lags = ar_lags,
  ma_lags = ma_lags, first = first, family = family,
  ma_init = "garmafit", ma_scale = "response"
)
eta_first <- b[first] + sum(phi * (z[first - ar_lags] - b[first - ar_lags])) +
  sum(theta * (y[first - ma_lags] - 1))
stopifnot(all(response_path$eta[seq_len(first - 1L)] == 0),
          all(response_path$mu[seq_len(first - 1L)] == 1),
          isTRUE(all.equal(response_path$eta[first], eta_first)))

# A long conditioning period can still be part of the forecast history.
set.seed(91)
dados <- data.frame(y = rnorm(25) + 2)
for (scale in c("predictor", "response")) {
  fit <- garma_fit(
    y ~ 1, dados, ma_lags = 13L, condition = 16L,
    ma_init = "garmafit", ma_scale = scale, hessian = FALSE, trace = FALSE
  )
  first_forecast <- predict(fit, h = 4L, method = "plugin")
  initial <- seq_len(fit$condition)
  from <- nrow(dados) + 1L - fit$ma_lags
  lagged <- if (scale == "predictor") fit$z[from] else dados$y[from]
  expected <- unname(fit$beta + fit$ma * lagged)
  stopifnot(
    all(fit$state$eta_raw[initial] == 0),
    all(is.na(fitted(fit)[initial])),
    isTRUE(all.equal(first_forecast$eta[1L], expected))
  )
  without_raw <- fit
  without_raw$state$eta_raw <- without_raw$state$mu_raw <- NULL
  stopifnot(
    identical(first_forecast, predict(without_raw, h = 4L, method = "plugin")),
    identical(simulate(fit, h = 4L, seed = 1L),
              simulate(without_raw, h = 4L, seed = 1L))
  )
}
