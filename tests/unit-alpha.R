library(garmaflex)

# Parametro alpha original na interface, no construtor e na ligacao.
fam <- UO_B()
stopifnot(identical(names(fam$parameters), c("mu", "alpha")),
          identical(fam$alpha.link, "log"),
          identical(fam$garma_defaults$alpha, 2),
          identical(names(UO("B")$parameters), names(fam$parameters)),
          identical(names(formals(dUO_B)), c("x", "mu", "alpha", "log")),
          identical(names(formals(rUO_B)), c("n", "mu", "alpha")))

# Comparacao com formulas diretas independentes em pontos moderados.
for (alpha in c(0.1, 0.3, 1, 2, 5, 30)) {
  mu <- 0.63
  x <- seq(0.1, 0.9, length.out = 17)
  p <- c(0.02, 0.1, 0.5, 0.8)
  beta <- log(tanh(log(2)/(2*alpha)))/log(mu)
  h <- 2 * atanh(x^beta)
  # Densidade em log evita subtrair numeros de magnitudes diferentes.
  logd <- log(2*alpha*beta) + (beta-1)*log(x) -
    log1p(-x^(2*beta)) - alpha*h
  # As formulas diretas perdem precisao em alpha pequeno; tolerancia explicita.
  stopifnot(max(abs(pUO_B(x, mu, alpha) - (-expm1(-alpha*h)))) < 1e-9,
            max(abs(dUO_B(x, mu, alpha, log = TRUE) - logd)) < 1e-8,
            max(abs(qUO_B(p, mu, alpha) - qUO_A(p, mu, beta))) < 1e-9,
            abs(pUO_B(mu, mu, alpha) - 0.5) < 1e-12,
            abs(qUO_B(0.5, mu, alpha) - mu) < 1e-12)
}

# A coordenada lambda nao e formada na escala natural para alpha pequeno.
# Testa a identidade da mediana e a densidade em cenarios de underflow.
for (alpha in c(1e-300, 1e-8, 0.0001, 0.001, 1, 1e8, 1e300)) {
  for (mu in c(1e-300, 0.63, 1-.Machine$double.eps/2)) {
    stopifnot(abs(pUO_B(mu, mu, alpha) - 0.5) < 1e-10,
              abs(qUO_B(0.5, mu, alpha)/mu - 1) < 1e-10,
              abs(qUO_B(log(0.5), mu, alpha, lower.tail = FALSE,
                        log.p = TRUE)/mu - 1) < 1e-10,
              is.finite(dUO_B(mu, mu, alpha, log = TRUE)))
    set.seed(88)
    ys <- rUO_B(10, mu, alpha)
    stopifnot(all(is.finite(ys)), all(ys > 0 & ys < 1))
  }
}

# Cria uma familia de referencia que estima a coordenada lambda anterior.
# A mudanca de coordenada nao altera a distribuicao nem a verossimilhanca.
a_from_l <- function(lambda) log(2)/(2*atanh(exp(-lambda)))
legacy <- garma_family(
  name = "UO_B_lambda_reference", type = "Continuous", mu_link = "logit",
  extra_links = list(lambda = "log"),
  d = function(x, mu, lambda, log=FALSE) dUO_B(x, mu, a_from_l(lambda), log=log),
  p = function(q, mu, lambda) pUO_B(q, mu, a_from_l(lambda)),
  q = function(p, mu, lambda) qUO_B(p, mu, a_from_l(lambda)),
  r = function(n, mu, lambda) rUO_B(n, mu, a_from_l(lambda)),
  defaults = list(mu = 0.5, lambda = 1.5),
  mu_valid = function(x) all(x > 0 & x < 1),
  y_valid = function(x) all(x > 0 & x < 1)
)

# Dados com forma moderada e amostra suficiente para teste de inferencia.
set.seed(198)
dat <- data.frame(y = rUO_B(400, mu = 0.6, alpha = 2))
fit <- garma_fit(y ~ 1, dat, family = UO_B(), ar_lags = 1,
                 condition = 5, trace = FALSE)
ref <- garma_fit(y ~ 1, dat, family = legacy, ar_lags = 1,
                 condition = 5, trace = FALSE)
stopifnot(fit$convergence == 0L, ref$convergence == 0L,
          "link:alpha" %in% names(coef(fit)),
          !("link:lambda" %in% names(coef(fit))),
          abs(as.numeric(logLik(fit)-logLik(ref))) < 1e-5,
          abs(fit$state$extra$alpha-a_from_l(ref$state$extra$lambda)) < 1e-3,
          max(abs(fitted(fit)[fit$keep]-fitted(ref)[ref$keep])) < 1e-4)

# A inferencia na escala natural usa a covariancia selecionada na escala link.
s <- summary(fit)
a <- unname(coef(fit)["link:alpha"])
v <- vcov(fit)["link:alpha", "link:alpha"]
stopifnot(is.finite(v), v > 0,
          isTRUE(all.equal(s$extra_inference["alpha", "Estimate"], exp(a))),
          isTRUE(all.equal(s$extra_inference["alpha", "Std. Error"], exp(a)*sqrt(v))),
          isTRUE(all.equal(s$extra_inference["alpha", "95% Lower"], exp(a-qnorm(.975)*sqrt(v)))),
          isTRUE(all.equal(s$extra_inference["alpha", "95% Upper"], exp(a+qnorm(.975)*sqrt(v)))))
# Compara tambem o erro padrao em alpha pela transformacao de log(lambda).
# d(alpha)/d(log(lambda)) = alpha*lambda/[H(exp(-lambda),1)*sinh(lambda)].
lambda <- ref$state$extra$lambda
alpha_ref <- a_from_l(lambda)
H <- 2*atanh(exp(-lambda))
derivative <- alpha_ref*lambda/(H*sinh(lambda))
se_ref <- derivative*sqrt(vcov(ref)["link:lambda", "link:lambda"])
stopifnot(is.finite(se_ref), abs(se_ref/s$extra_inference["alpha","Std. Error"]-1) < 0.01)
# Sem covariancia, NA deve ser preservado; nenhum EP artificial e criado.
no_h <- garma_fit(y ~ 1, dat, family = UO_B(), ar_lags = 1,
                  condition = 5, hessian = FALSE, trace = FALSE)
stopifnot(all(is.na(summary(no_h)$extra_inference[1, -1])))
