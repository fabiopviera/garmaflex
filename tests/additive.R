# Testa a verossimilhança penalizada, reconstrução de bases e inferência.
library(garmaflex)
set.seed(721)
# Covariável contínua com tendência não linear e componente autoregressivo.
n <- 150L
d <- data.frame(x = seq(0, 1, length.out = n), z = rnorm(n))
d$y <- sin(2*pi*d$x) + .3*d$z + as.numeric(stats::arima.sim(list(ar = .4), n = n, sd = .25))
# Duas escolhas de algoritmo com penalidade fixa e amostra efetiva idêntica.
m <- garma_fit(y ~ s(x, k = 8, bs = "cr") + z, d, ar_lags = 1,
               condition = 5, sp = 1, trace = FALSE)
b <- garma_fit(y ~ s(x, k = 8, bs = "cr") + z, d, ar_lags = 1,
               condition = 5, sp = 1, optimizer = "optim", method = "BFGS", trace = FALSE)
# Compara o valor objetivo, não exige igualdade bit a bit entre algoritmos.
stopifnot(m$convergence == 0L, b$convergence == 0L,
          abs(m$penalized_log_likelihood - b$penalized_log_likelihood) < .01,
          identical(b$optim_method, "BFGS"),
          m$penalty_value > 0, is.finite(m$edf), m$edf < length(coef(m)),
          abs(m$log_likelihood - m$penalty_value - m$penalized_log_likelihood) < 1e-8,
          all(is.finite(vcov(m))), isTRUE(m$inference$hessian$steps_agree),
          nobs(m) == n - 5L)
# Verifica a relação de AIC/BIC com a log-verossimilhança não penalizada.
stopifnot(abs(AIC(m) - (-2*as.numeric(logLik(m)) + 2*m$edf)) < 1e-8,
          abs(BIC(m) - (-2*as.numeric(logLik(m)) + log(nobs(m))*m$edf)) < 1e-8,
          is.na(summary(m)$aicc), all(is.na(summary(m)$coefficients[grep("s(x)", rownames(summary(m)$coefficients), fixed=TRUE), "Pr(>|z|)"])))
# A reconstrução da matriz nos próprios dados usa os mesmos nós e restrições.
new <- garmaflex:::garma_new_spline_design(m$additive, d)
stopifnot(max(abs(new$X - model.matrix(m))) < 1e-9)
# Os efeitos extraídos coincidem com o produto da base pelo vetor estimado.
eff <- smooth_effects(m)
ii <- m$additive$smooths[[1]]$index
stopifnot(max(abs(eff$estimate - drop(model.matrix(m)[,ii,drop=FALSE] %*% m$beta[ii]))) < 1e-9,
          all(is.finite(eff$se)), all(eff$lower <= eff$estimate), all(eff$upper >= eff$estimate))
# A previsão determinística e a simulação futura usam o mesmo desenho.
p <- predict(m, newdata = d[1:4,], method = "plugin")
draw <- simulate(m, nsim = 5, newdata = d[1:4,], seed = 4)
stopifnot(nrow(p) == 4L, identical(dim(draw), c(4L,5L)), all(is.finite(draw)))
# Sem penalidade, os graus de liberdade correspondem ao número de coeficientes.
unpen <- garma_fit(y ~ s(x,k=6), d, sp = 0, trace = FALSE)
stopifnot(unpen$edf == length(coef(unpen)))
# Verifica os métodos de otimização em um problema estático bem identificado.
for (method in c("BFGS", "Nelder-Mead", "CG")) {
  fit <- garma_fit(y ~ 1, d, optimizer = "optim", method = method, trace = FALSE)
  stopifnot(fit$convergence == 0L, identical(fit$optim_method, method),
            abs(as.numeric(coef(fit)[1]) - mean(d$y)) < .005)
}
# Seleção de ordens com EDF e condicionamento comum.
grid <- garma_select(y ~ s(x,k=6), d, ar_grid = list(integer(),1L),
                     ma_grid = list(integer()), sp = 1, trace = FALSE)
stopifnot(all(grid$table$nobs == n - 1L), any(grid$table$eligible))
# Envelope com reajuste na base e penalidade originais.
env <- garma_envelope(m, nsim = 4, type = "both", seed = 100, plot = FALSE)
stopifnot(env$valid >= 2L, nrow(env$panels$normal) == nobs(m))
# Cox-Snell usa a referência exponencial sem aplicar valor absoluto.
env_cs <- garma_envelope(m, nsim = 3, type = "exponential", seed = 9, plot = FALSE)
stopifnot(identical(env_cs$residual_type,"cox-snell"),
          identical(names(env_cs$panels),"exponential"),
          all.equal(env_cs$panels$exponential$x, qexp(ppoints(nobs(m)))) == TRUE)
# Verifica também o caso não-gaussiano: contagens com covariável suave.
d$y <- rpois(n, exp(1 + sin(2*pi*d$x)/2))
po <- garma_fit(y ~ s(x,k=6,bs="cr"), d, family="PO", trace=FALSE)
stopifnot(po$convergence == 0L, all(is.finite(residuals(po,seed=1))),
          all(fitted(po)>0))
# A variável denominada s não deve ser confundida com uma chamada de spline.
d$s <- d$x
stopifnot(is.null(garma_fit(y~s,d,family="PO", trace=FALSE)$additive))
# Produtos tensoriais e termos inválidos devem ser recusados.
stopifnot(inherits(try(garma_fit(y ~ mgcv::te(x,z),d,trace=FALSE),silent=TRUE),"try-error"),
          inherits(try(garma_fit(y ~ s(x,z),d,trace=FALSE),silent=TRUE),"try-error"))
