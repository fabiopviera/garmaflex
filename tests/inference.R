library(garmaflex)
set.seed(29)
d <- data.frame(y = rnorm(100, 0, 2))
fit <- garma_fit(y ~ 1, d, trace = FALSE)
variance <- mean((d$y - mean(d$y))^2)
expected <- c(variance / nrow(d), 1 / (2 * nrow(d)))
stopifnot(
  identical(fit$inference$method, "hessian"),
  isTRUE(fit$inference$hessian$steps_agree),
  fit$inference$max_score < fit$inference$score_tol,
  isTRUE(all.equal(unname(diag(vcov(fit))), expected, tolerance = 1e-5)),
  isTRUE(all.equal(vcov(fit), vcov(fit, method = "hessian"))),
  all(is.finite(vcov(fit, method = "opg"))),
  all(is.finite(vcov(fit, method = "sandwich"))),
  nrow(summary(fit)$coefficients) == length(coef(fit))
)

opg_fit <- garma_fit(y ~ 1, d, trace = FALSE, vcov_method = "opg")
stopifnot(
  identical(opg_fit$inference$method, "opg"),
  isTRUE(all.equal(vcov(opg_fit), vcov(fit, method = "opg")))
)

quiet <- capture.output(disabled <- garma_fit(
  y ~ 1, d, trace = FALSE, control = list(trace = 1), hessian = FALSE
))
stopifnot(
  length(quiet) == 0L,
  all(is.na(vcov(disabled))),
  is.null(disabled$inference$hessian),
  isTRUE(all.equal(coef(disabled), coef(fit)))
)

# Curvatura singular nao deve ser mascarada pela OPG em modo auto.
contributions <- function(par) c(par[1] - par[1]^2, -par[1] - par[1]^2, par[2], -par[2])
warnings_msg <- character()
singular <- withCallingHandlers(
  garmaflex:::garma_inference(
    c(a = 0, b = 0), function(p) -sum(contributions(p)), contributions,
    0L, TRUE, "auto", 0.01, FALSE
  ),
  warning = function(w) {
    warnings_msg <<- c(warnings_msg, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
stopifnot(
  identical(singular$method, "none"),
  all(is.na(singular$covariance)),
  all(is.finite(singular$matrices$opg)),
  any(grepl("Hessiana principal", warnings_msg, fixed = TRUE))
)
