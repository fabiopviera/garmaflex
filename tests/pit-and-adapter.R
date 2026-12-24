# Testa PIT, escalas residuais, gráficos e contrato gamlss2.
library(garmaflex)
set.seed(61)
n <- 120L
d <- data.frame(x = seq(-1,1,length.out=n))
d$y <- rpois(n, exp(1 + .5*d$x))
# PO: as probabilidades condicionais são aleatorizadas nos saltos da CDF.
m <- garma_fit(y ~ x, d, family="PO", ar_lags=1, condition=5, trace=FALSE)
u <- residuals(m, type="pit", seed=9)
r <- residuals(m, type="quantile", seed=9)
cs <- residuals(m, type="cox-snell", seed=9)
# A mesma semente deve gerar exatamente o mesmo PIT em todas as escalas.
stopifnot(all(is.na(u[1:5])), all(u[m$keep]>=0 & u[m$keep]<=1),
          max(abs(r[m$keep] - qnorm(u[m$keep]))) < 1e-10,
          max(abs(cs[m$keep] + log1p(-u[m$keep]))) < 1e-10)
# A obtenção dos PIT conserva o estado global do gerador.
before <- .Random.seed
invisible(garma_pit(m, seed=9, plot=FALSE))
stopifnot(identical(before,.Random.seed))
# Diagnósticos reaproveitam a realização PIT e retornam objetos extraíveis.
dg <- garma_diagnostics(m, type="cox-snell", seed=9, plot=FALSE)
stopifnot(all.equal(dg$pit,u[m$keep]) == TRUE,
          all.equal(dg$residuals,cs[m$keep]) == TRUE,
          inherits(garma_plot_data(dg,"acf"),"acf"),
          nrow(garma_plot_data(dg,"qq")) == nobs(m),
          identical(unname(dg$reference),c(1,1,2,9)))
# Todos os painéis devem gerar saída em dispositivo não interativo.
file <- tempfile(fileext=".pdf")
grDevices::pdf(file)
plot(dg)
plot(m, which=c("pit","half-normal","qq"),seed=9)
invisible(garma_pit(m,seed=9))
grDevices::dev.off()
stopifnot(file.info(file)$size > 0)
unlink(file)
# Fixture independente do pacote gamlss2: reproduz o seu contrato documentado
# nos fontes disponibilizados, sem declarar que é a instalação de gamlss2.
g2 <- structure(list(family="NormalAdapter", names=c("mu","sigma"),
                     type="continuous", links=c(mu="identity",sigma="log"),
                     pdf=function(par,y,log=FALSE) dnorm(y,par$mu,par$sigma,log=log),
                     cdf=function(par,y) pnorm(y,par$mu,par$sigma),
                     random=function(n,par) rnorm(n,par$mu,par$sigma),
                     quantile=function(par,p) qnorm(p,par$mu,par$sigma)),
                class="gamlss2.family")
# Confere equivalência com a distribuição Normal nativa.
d$y <- rnorm(n, 1+d$x,.5)
a <- garma_fit(y~x,d,family=g2,trace=FALSE)
b <- garma_fit(y~x,d,family="NO",trace=FALSE)
stopifnot(a$convergence==0L, max(abs(coef(a)-coef(b)))<1e-5,
          max(abs(residuals(a)-residuals(b)))<1e-4,
          all(is.finite(simulate(a,nsim=2,newdata=d[1:2,],seed=5))))
# Confere que a mediana de uma família GAMLSS genérica pode usar q().
stopifnot(max(abs(fitted(a,type="median")-fitted(a)))<1e-10)
# DLS: o limite estrito precisa alinhar mu vetorial quando há zeros.
f <- DLS("normal")$garma_distribution
q <- c(0,1,0,2,4)
mu <- c(.5,1.2,2.3,3.4,4.5)
left <- f$p_left(q,mu=mu,sigma=.5)
expected <- vapply(seq_along(q),function(i) f$p_left(q[i],mu=mu[i],sigma=.5),numeric(1))
stopifnot(max(abs(left-expected))<1e-12)
